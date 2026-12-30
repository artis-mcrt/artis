#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

# same input files as the test classicmode_1d_3dgrid, and then the energydistribution.txt and the energyrate.txt of this
# test, and the checksum files
make_model_folder classicmode_1d_3dgrid_thermalinput_testrun atomicdata_classic.tar.xz \
    classicmode_1d_3dgrid_inputfiles classicmode_1d_3dgrid_thermalinput_inputfiles

copypreset artisoptions_classic.h

setoption NUM_PACKETS '6e4'

setoption GRID_TYPE_OVERRIDE 'GridType::CARTESIAN3D'

setoption VPKT_ON 'true'
setoption VPKT_WRITE_CONTRIBS 'true'

setoption THERMAL_ENERGY_INPUT_FROM_FILES 'true'

cd -

set +x
