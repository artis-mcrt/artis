#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

modelpath=classicmode_1d_3dgrid_testrun

setup_classic_model "$modelpath" classicmode_1d_3dgrid_inputfiles

setoption GRID_TYPE_OVERRIDE 'GridType::CARTESIAN3D'

setoption VPKT_ON 'true'
setoption VPKT_WRITE_CONTRIBS 'true'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
