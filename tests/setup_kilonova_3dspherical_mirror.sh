#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

make_model_folder kilonova_3dspherical_mirror_testrun atomicdata_feconi.tar.xz kilonova_3dspherical_mirror_inputfiles

copypreset artisoptions_kilonova_lte.h

setoption NUM_PACKETS '3.2e5'

setoption RATECOEFF_TABLESIZE '20'
setoption MINTEMP '1000.'
setoption MAXTEMP '20000.'

setoption KEEP_ESCAPED_GAMMAS 'true'

setoption USE_LUT_PHOTOION 'true'

cd -

set +x
