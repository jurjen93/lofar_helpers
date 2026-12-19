#!/bin/bash

FACET=$1

MAJOR=1.51
MINOR=1.00
PA=108.85

wsclean \
-beam-shape $MAJOR $MINOR $PA \
-restore \
facet_${FACET}-MFS-residual.fits \
facet_${FACET}-MFS-model.fits \
facet_${FACET}-MFS-image.restored.fits
