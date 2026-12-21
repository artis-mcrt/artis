#!/usr/bin/env zsh

set -x

source ./setupfuncs.sh

modelpath=kilonova_1d_timedepnlte_testrun

getatomicdata atomicdata_sryzrlace.tar.zst

mkdir -p $modelpath

cd $modelpath

# the model files of the kilonova_1d test. The atomic data archive supplies compositiondata.txt, and
# the second rsync below supplies the input and checksum files of this test
rsync -av --exclude="compositiondata.txt" ../kilonova_1d_inputfiles/ ./

tar -xf ../atomicdata_sryzrlace.tar.zst --directory ./

# --ignore-times: the input files of this test have the same size as the files of the kilonova_1d
# test. After a checkout they also have the same modification time. Without the option rsync skips them.
rsync --ignore-times -av ../kilonova_1d_timedepnlte_inputfiles/ ./

ln -s ../../ artis

copypreset artisoptions_kilonova_nlte.h

# Scale the model to a typical kilonova: ten times the mass and one third of the velocity of the
# kilonova_1d model, which gives 0.044 Msun below 0.16 c. The shape of the density profile does not
# change. The model then holds the density of a 0.05 Msun kilonova below 0.15 c to inside 13 percent
# over the whole time range of the test. The thin fast model of the kilonova_1d test is about 300
# times less dense at the same time, and the thermal balance of such a model has no solution.
awk 'BEGIN{n=0; logscale=log(27*10)/log(10)} /^#/{print; next} {n++; if(n<=2){print; next} if(NF>4){$2=sprintf("%.6f",$2/3); $3=sprintf("%.8f",$3+logscale)}; print}' <(zstdcat model.txt.zst) | zstd -q -o model_scaled.txt.zst
mv model_scaled.txt.zst model.txt.zst

# The collisional cooling over all 2.6 million transitions otherwise takes most of the run time
setnlevelsmax 150

# the 1D model has 25 cells and the 2D model had 128, so fewer packets give the same number of
# packets for each cell
setoption NUM_PACKETS '8e4'

setoption RATECOEFF_TABLESIZE '40'

# a few near-vacuum cells reach NLTE_TE_NNE_MAXITER in every timestep, so this limit keeps the run time of the test low
setoption NLTE_TE_NNE_MAXITER '10'

# element_z == 58 is cerium. This test gives cerium no NLTE level, so that it tests the hybrid mode:
# the NLTE solver holds Sr, Y, Zr, and La, and calculate_ion_balance_nne() holds cerium with the
# photoionisation balance. The mode covers the ion balance of both kinds of element in one cell, the
# sum of the electron contributions, and the rule of chargetransfer.cc that a reaction needs NLTE
# levels on both sides. Keep at least one element at zero, or the test loses the hybrid mode.
setoption ION_NLEVELS_EXCITED_NLTE '{ return (element_z == 58) ? 0 : 20; }'

setoption FORCE_SAHA_ION_BALANCE '{ return false; }'

setoption NLEVELS_ADD_MISSING_COLLISIONAL_TRANSITIONS '{ return 10; }'

setoption COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS 'true'

setoption USE_COMOVING_DENSITY_AND_PROPER_TIME 'true'
setoption RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH 'true'

setoption MINTEMP '500.'
setoption MAXTEMP '100000.'
setoption DETAILED_BF_ESTIMATORS_LEVEL_SELECTED '{ return true; }'

setoption MULTIBIN_RADFIELD_FIRST_TIMESTEP '2'
setoption DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP '2'

setoption NLTE_USE_GTH_SOLVER 'false'

setoption NLTE_TIME_DEPENDENT_FIRST_TIMESTEP '3'

setoption ENABLE_CHARGE_TRANSFER_REACTIONS 'true'

setoption KEEP_ESCAPED_GAMMAS 'true'

cd -

set +x
