#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

modelpath=kilonova_3dspherical_mirror_testrun

prepare_model_folder atomicdata_feconi.tar.xz "$modelpath" kilonova_3dspherical_mirror_inputfiles

ln -s ../../ artis

copypreset artisoptions_kilonova_lte.h

set_kilonova_packets_and_rates

setoption KEEP_ESCAPED_GAMMAS 'true'

setoption USE_LUT_PHOTOION 'true'

cd -

set +x
