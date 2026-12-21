from argparse import ArgumentParser
import shutil

import numpy as np
from scipy.constants import speed_of_light
import tables

__author__ = "Jurjen de Jong"


circ2lin_math = """
-----------------------------
XX = RR + RL + LR + LL
XY = iRR - iRL + iLR - iLL
YX = -iRR - iRL + iLR + iLL
YY = RR - RL - LR + LL
-----------------------------
"""


class PhaseRotate:
    """
    Make template h5 with default values (phase=0 and amplitude=1) and convert to phase rotate matrix for
    polarization alignment between different observations.
    """

    def __init__(self, name_in, name_out, freqs=None):
        """
        :param name_in: input h5parm (from which to take the frequencies, antennas and directions)
        :param name_out: output h5parm
        :param freqs: frequencies in Hz (default: from name_in)
        """

        shutil.copyfile(name_in, name_out)
        self.h5 = tables.open_file(name_out, 'r+')
        self.axes = ['time', 'freq', 'ant', 'dir', 'pol']
        if freqs is not None:
            self.freqs = freqs
        else:
            self.freqs = self.h5.root.sol000.phase000.freq[:]
        self.ant = self.h5.root.sol000.phase000.ant[:]
        if 'dir' in self.h5.root.sol000.phase000.val.attrs["AXES"].decode('utf8'):
            self.dir = self.h5.root.sol000.phase000.dir[:]
        else:
            self.dir = np.array([b'Dir00'], dtype='|S5')

    def update_array(self, st, new_val, arrayname):
        """
        Update array

        :param st: soltab
        :param new_val: new values
        :param arrayname: array name (val, weight, pol, dir, or freq)
        """
        if arrayname in st:
            valtype = str(st._f_get_child(arrayname).dtype)
            st._f_get_child(arrayname)._f_remove()
        elif arrayname == 'pol':
            valtype = '|S2'
        else:
            valtype = str(new_val.dtype)
        if 'float' in str(valtype):
            if '16' in valtype:
                atomtype = tables.Float16Atom()
            elif '32' in valtype:
                atomtype = tables.Float32Atom()
            elif '64' in valtype:
                atomtype = tables.Float64Atom()
            else:
                atomtype = tables.Float64Atom()
            self.h5.create_array(st, arrayname, new_val.astype(valtype), atom=atomtype)
        else:
            self.h5.create_array(st, arrayname, new_val.astype(valtype))
        if arrayname == 'val' or arrayname == 'weight':
            st._f_get_child(arrayname).attrs['AXES'] = bytes(','.join(self.axes), 'utf-8')

        return self

    def make_template(self, shape=None, polrot=None):
        """
        Make template h5

        :param shape: shape of values and weights solution table (default: (1, freq, ant, dir, 4))
        :param polrot: make rotation matrix to align polarization
        """

        print("1) MAKE TEMPLATE H5PARM")
        amplitudedone = False
        for solset in self.h5.root._v_groups.keys():
            ss = self.h5.root._f_get_child(solset)
            for soltab in ss._v_groups.keys():
                st = ss._f_get_child(soltab)

                # the template has 1 time and 4 polarizations, so the values must match those axes
                if shape is None or polrot is not None:
                    shape = (1, len(self.freqs), len(self.ant), len(self.dir), 4)

                if 'phase' in soltab:
                    new_val = np.zeros(shape)
                elif 'amplitude' in soltab:
                    new_val = np.ones(shape)
                    new_val[..., 1] = 0
                    new_val[..., 2] = 0
                    amplitudedone = True
                else:
                    continue
                self.time = np.array([st.time[:][0]])
                self.update_array(st, new_val, 'val')
                self.update_array(st, np.ones(shape), 'weight')
                self.update_array(st, self.time, 'time')
                self.update_array(st, np.array(['XX', 'XY', 'YX', 'YY']), 'pol')
                self.update_array(st, self.freqs, 'freq')
                self.update_array(st, self.dir, 'dir')

            if not amplitudedone:
                pass
                # TODO: add

        return self

    def circ2lin(self):
        """
        Convert circular polarization to linear polarization

        XX = RR + RL + LR + LL
        XY = iRR - iRL + iLR - iLL
        YX = -iRR - iRL + iLR + iLL
        YY = RR - RL - LR + LL

        :return: linear polarized solutions
        """

        print('\n3) CONVERTING CIRCULAR TO LINEAR POLARIZATION\n'
              '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%'
              + circ2lin_math +
              '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')

        if 'amplitude000' not in self.h5.root.sol000 or 'phase000' not in self.h5.root.sol000:
            raise ValueError('circ2lin needs sol000/phase000 and sol000/amplitude000 in the input h5parm')

        G = self.h5.root.sol000.amplitude000.val[:] * np.exp(self.h5.root.sol000.phase000.val[:] * 1j)

        XX = (G[..., 0] + G[..., -1])
        XY = 1j * (G[..., 0] - G[..., -1])
        YX = 1j * (G[..., -1] - G[..., 0])
        YY = (G[..., 0] + G[..., -1])

        XX += (G[..., 2] + G[..., 1])
        XY += 1j * (G[..., 2] - G[..., 1])
        YX += 1j * (G[..., 2] - G[..., 1])
        YY -= (G[..., 1] + G[..., 2])

        XX /= 2
        XY /= 2
        YX /= 2
        YY /= 2

        G_new = np.zeros(G.shape[0:-1] + (4,)).astype(np.complex128)

        G_new[..., 0] += XX
        G_new[..., 1] += XY
        G_new[..., 2] += YX
        G_new[..., 3] += YY

        G_new = np.where(abs(G_new) < 10 * np.finfo(float).eps, 0, G_new)

        phase = np.angle(G_new)
        amplitude = abs(G_new)

        self.update_array(self.h5.root.sol000.phase000, phase, 'val')
        self.update_array(self.h5.root.sol000.amplitude000, amplitude, 'val')

        return G_new

    def rotate(self, intercept, rotation_measure):
        r"""
        Rotate angle by the following matrix:
         /e^(i*rho)  0 \
        |              |
         \ 0         1/

        :param intercept: intercept
        :param rotation_measure: rotation measure in rad/m^2
        """
        print('\n2) ADD PHASE ROTATION')

        phaserot = intercept + rotation_measure * (speed_of_light / self.freqs) ** 2

        mapping = list(zip(list(self.freqs), list(phaserot)))
        print('########################\nFrequency to rotation in radian (circular base):\n------------------------')
        for element in mapping:
            print(str(int(element[0])) + 'Hz --> ' + str(round(element[1], 3)) + 'rad')

        # print('Rotate with rotation angle: '+str(intercept) + ' radian')
        for solset in self.h5.root._v_groups.keys():
            ss = self.h5.root._f_get_child(solset)
            for soltab in ss._v_groups.keys():
                if 'phase' in soltab:
                    phaseval = ss._f_get_child(soltab).val[:]
                    # same phaserot for all antennas and directions, on the first polarization
                    phaseval[0, :, :, :, 0] += phaserot[:, np.newaxis, np.newaxis]
                    self.update_array(ss._f_get_child(soltab), phaseval, 'val')
        print("########################")

        self.circ2lin()

        return self


def parse_args():
    parser = ArgumentParser(description='Make a template h5parm, or a phase rotation h5parm to align polarization between observations.')
    parser.add_argument('--h5_in', type=str, help='Input h5parm (gives frequencies, antennas and directions)', required=True)
    parser.add_argument('--h5_out', type=str, help='Output h5parm', required=True)
    parser.add_argument('--intercept', type=float, help='Intercept of rotation angle in radians')
    parser.add_argument('--RM', type=float, default=0.0, help='Rotation measure in rad/m^2')
    return parser.parse_args()


def main():
    args = parse_args()
    phaserot = PhaseRotate(args.h5_in, args.h5_out)
    try:
        if args.intercept is None:
            phaserot.make_template()
        else:
            phaserot.make_template(polrot=True)
            phaserot.rotate(intercept=args.intercept, rotation_measure=args.RM)
    finally:
        phaserot.h5.close()


if __name__ == '__main__':
    main()
