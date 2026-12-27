#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

# same input files as the test kilonova_2d, and then the phixsdata_v2.txt of this test, and the checksum files
make_model_folder kilonova_2d_barnesthermalisation_testrun atomicdata_feconi.tar.xz \
    kilonova_2d_inputfiles kilonova_2d_barnesthermalisation_inputfiles

copypreset artisoptions_kilonova_lte.h

setoption NUM_PACKETS '3.2e5'

setoption RATECOEFF_TABLESIZE '20'
setoption MINTEMP '1000.'
setoption MAXTEMP '20000.'

setoption PARTICLE_THERMALISATION_SCHEME 'ParticleThermalisationScheme::BARNES'

setoption GAMMA_THERMALISATION_SCHEME 'GammaThermalisationScheme::BARNES'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
