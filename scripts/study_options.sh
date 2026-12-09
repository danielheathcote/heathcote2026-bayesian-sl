# The options of preconditioner_study.py for the configuration of the paper:
# source this, then use $COMMON.
#
#   source study_options.sh
#   python preconditioner_study.py --cases altimetry \
#       --variants local-low-rank+vecchia-40 $COMMON
#
# LMAX, SPACING and THREADS may be set first. The block cache keeps built
# GRACE blocks between runs (empty it after any change to the code); it is
# under PYSLFP_DATA unless BLOCK_CACHE names another folder.
#
# The priors, the noise and the data are those of run_all.sh, whose variables
# for the fitted scales and exponents are read here too.
LMAX="${LMAX:-383}"
SPACING="${SPACING:-1.0}"
THREADS="${THREADS:-8}"
BLOCK_CACHE="${BLOCK_CACHE:-${PYSLFP_DATA:-$HOME/.pyslfp_data}/block_cache}"
SOURCES="--source-order 1.25 --prior-taper-degree ${PRIOR_TAPER_DEGREE:-180} \
--prior-taper-order 3.0 --source-reference-degree 383 \
--ice-std-mm 80.0 --ice-scale-km ${ICE_SCALE_KM:-770.0} --ice-prior-order ${ICE_ORDER:-0.65} \
--ice-modulation ${ICE_MODULATION:-margin} --ice-margin-scale-km 180.0 \
--ice-margin-growth ${ICE_MARGIN_GROWTH:-10.3} \
--land-water-std-mm 65.0 --land-water-scale-km ${LAND_WATER_SCALE_KM:-2253.0} \
--land-water-prior-order ${LAND_WATER_ORDER:-0.69}"
OCEAN="--steric-std-mm 46.0 --steric-scale-km ${STERIC_SCALE_KM:-306.0} --steric-order 3.0 \
--manometric-std-mm 8.0 --manometric-scale-km ${MANOMETRIC_SCALE_KM:-5997.0} \
--manometric-order ${MANOMETRIC_ORDER:-0.79}"
COMMON="--max-iterations 400 --lmax $LMAX --spacing $SPACING --obs-degree 96 \
--load-scale-km 500.0 --prior-order 3.0 --prior-shift 0.0 --load-order 0.25 \
--land-water $SOURCES \
--ocean-prior steric --field-order 1.25 $OCEAN \
--steric-depth-scale-m ${STERIC_DEPTH_SCALE_M:-0.0} \
--grace-coefficient-errors 2007 2008 --gia-years 1.0 --gia-model caron \
--serial-threads $THREADS --block-cache $BLOCK_CACHE"
export OMP_NUM_THREADS="$THREADS"
