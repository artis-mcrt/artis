#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

make_model_folder classicmode_1d_3dgrid_testrun atomicdata_classic.tar.xz classicmode_1d_3dgrid_inputfiles

copypreset artisoptions_classic.h

setoption NUM_PACKETS '6e4'

setoption GRID_TYPE_OVERRIDE 'GridType::CARTESIAN3D'

setoption VPKT_ON 'true'
setoption VPKT_WRITE_CONTRIBS 'true'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
