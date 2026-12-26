#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

modelpath=classicmode_3d_formatversion2_testrun

setup_classic_model "$modelpath" classicmode_3d_formatversion2_inputfiles

setoption VPKT_ON 'true'
setoption VPKT_WRITE_CONTRIBS 'true'
setoption VPKT_USE_BINNED_OPACITIES 'true'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
