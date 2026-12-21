from argparse import ArgumentParser
import ast
import os
import shutil
import subprocess

import numpy as np
import tables

__author__ = "Jurjen de Jong"


def soltab_type(st):
    """
    Soltab type (phase, amplitude, ...) from its TITLE, falling back to the soltab name
    """

    return st._v_title or st._v_name


def repack(h5_tmp, h5_out):
    """
    Repack h5_tmp into h5_out to free the space of removed nodes, then remove h5_tmp
    """

    if shutil.which('h5repack'):
        cmd = ['h5repack', h5_tmp, h5_out]
    elif shutil.which('ptrepack'):
        cmd = ['ptrepack', '--overwrite', f'{h5_tmp}:/', f'{h5_out}:/']
    else:
        print('WARNING: h5repack and ptrepack not found, output is not repacked')
        shutil.move(h5_tmp, h5_out)
        return
    subprocess.run(cmd, check=True)
    os.remove(h5_tmp)


class Template:
    """
    Make a template h5parm with one direction and default solutions (phase 0, amplitude 1, weight 1)
    """
    def __init__(self, h5_in, template_name):

        shutil.copyfile(h5_in, template_name + '.tmp')
        self.template_name = template_name
        self.name_out = template_name+'.tmp'

    def make_template(self, coord=(0., 0.)):
        """
        Make template h5 with 1 direction

        :param coord: (ra, dec) in radians for the output source table
        """
        # open output h5, which will be modified
        with tables.open_file(self.name_out, 'r+') as self.h5:

            # loop over solsets (example: sol000, sol001, ...)
            for solset in self.h5.root._v_groups.keys():
                ss = self.h5.root._f_get_child(solset)
                ss._f_get_child('source')._f_remove()
                values = np.array([(b'Dir00', coord)], dtype=[('name', 'S128'), ('dir', '<f4', (2,))])
                title = 'Source names and directions'
                self.h5.create_table(ss, 'source', values, title=title)

                # loop over soltabs (example: phase000, amplitude000, ...)
                for soltab in ss._v_groups.keys():
                    st = ss._f_get_child(soltab)
                    st_type = soltab_type(st)

                    if 'phase' in st_type or 'amplitude' in st_type:
                        for axes in ['val', 'weight']:
                            node = st._f_get_child(axes)
                            AXES = node.attrs['AXES']
                            axes_names = (AXES.decode('utf8') if isinstance(AXES, bytes) else AXES).split(',')
                            shape = list(node.shape)
                            if 'dir' in axes_names:
                                shape[axes_names.index('dir')] = 1

                            # only phases are zeros, others are ones
                            if 'phase' in st_type and axes != 'weight':
                                newvals = np.zeros(shape, dtype=node.dtype)
                            else:
                                newvals = np.ones(shape, dtype=node.dtype)

                            # create new value/weight table, keeping its attributes
                            attrs = {k: node.attrs[k] for k in node.attrs._f_list('user')}
                            node._f_remove()
                            new_node = self.h5.create_array(st, axes, newvals)
                            for k, v in attrs.items():
                                new_node.attrs[k] = v

                        # modify direction axes
                        if 'dir' in st:
                            st._f_get_child('dir')._f_remove()
                            self.h5.create_array(st, 'dir', np.array([b'Dir00']).astype('|S5'))
                    else:
                        print(f"WARNING: {soltab} to template? --> Script is not advanced enough to add {soltab} to template")

        print(f'Repack {self.name_out} -> {self.template_name}')
        repack(self.name_out, self.template_name)
        print(f'Created {self.template_name}')

        return self


def parse_float_list(string):
    """
    Parse '[1.2,3.1]' or '1.2,3.1' into a list of floats, or '[[...], ...]' into nested lists
    """

    if '[[' in string:
        return ast.literal_eval(string)
    else:
        string = string.strip('[]')
        # Convert each element to a float and return as a list
        return [float(num) for num in string.split(',') if num]


def parse_args():
    parser = ArgumentParser(description="Make template h5parm with one direction based on existing h5parm.")
    parser.add_argument('--h5_in', help='Input h5parm', required=True)
    parser.add_argument('--h5_out', help='Output h5parm', required=True)
    parser.add_argument('--outcoor', help='Output (ra, dec) in radians, example: [1.2,3.1]', type=str)

    return parser.parse_args()


def main():
    args = parse_args()

    if args.outcoor is not None:
        outcoor = parse_float_list(args.outcoor)
    else:
        outcoor = [0.0, 0.0]

    T = Template(args.h5_in, args.h5_out)
    T.make_template(outcoor)


if __name__ == '__main__':
    main()
