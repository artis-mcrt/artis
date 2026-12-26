#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

modelpath=kilonova_2d_expansionopac_testrun

prepare_model_folder atomicdata_feconi.tar.xz "$modelpath" kilonova_2d_inputfiles

# the phixsdata_v2.txt of this test, and the checksum files
rsync -av --ignore-times ../kilonova_2d_expansionopac_inputfiles/ ./

ln -s ../../ artis

copypreset artisoptions_kilonova_lte.h

setoption NUM_PACKETS '3.2e5'

set_kilonova_rate_table

setoption RPKT_USE_BINNED_OPACITIES 'true'
setoption RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY '1.'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
