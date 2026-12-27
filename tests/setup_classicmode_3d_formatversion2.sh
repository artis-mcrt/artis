#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

make_model_folder classicmode_3d_formatversion2_testrun atomicdata_classic.tar.xz \
    classicmode_3d_formatversion2_inputfiles

copypreset artisoptions_classic.h

setoption NUM_PACKETS '6e4'

setoption VPKT_ON 'true'
setoption VPKT_WRITE_CONTRIBS 'true'
setoption VPKT_USE_BINNED_OPACITIES 'true'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
