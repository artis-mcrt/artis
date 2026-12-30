#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

make_model_folder nebular_1d_3dgrid_testrun atomicdata_feconi.tar.xz nebular_1d_3dgrid_inputfiles

copypreset artisoptions_nltenebular.h

setoption NUM_PACKETS '4e6'

setoption GRID_TYPE_OVERRIDE 'GridType::CARTESIAN3D'

setoption RATECOEFF_TABLESIZE '20'
setoption MINTEMP '2000.'
setoption MAXTEMP '10000.'

setoption MULTIBIN_RADFIELD_FIRST_TIMESTEP '7'

setoption DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP '7'
setoption DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS 'false'

setoption WRITE_ION_HEATING_COOLING_RATES 'true'

cd -

set +x
