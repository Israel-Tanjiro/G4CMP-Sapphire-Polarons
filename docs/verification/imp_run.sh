#!/bin/bash
# imp_run.sh SOURCE N LAMBDA_um [LAMBDA_um ...]
# Impurity-scattering scan (Task 4, polaron-impurity-trapping): source as in
# rcut_run.sh (same seeds), all pairs (R_cut 20000 um), 1 us bound limit,
# trapping off, /sapphire/polaronImpurityMFP LAMBDA um ("inf" = off, the
# pure crystal).  Writes data/${IMP_DIR:-imp}/<SOURCE>_lam<LAMBDA>um_
# {tracks,events,kills}.csv, .mac, .log.
# Needs: SAPPHIRE_EXE (g4cmpSapphire), G4CMP_COMMIT, Geant4 and G4CMP env.
# TLIM_US (optional, default 1): /g4cmp/polaronMaxTime in us; /sapphire/maxTime
# is 1.1 x that.
# TA_LUKE (optional, 0/1, default 0): /g4cmp/polaronTALuke.
# LATTICE (optional, default Al2O3): /sapphire/lattice (Al2O3 or Al2O3_Heinz).
set -e
here=$(cd "$(dirname "$0")" && pwd)
out=$here/data/${IMP_DIR:-imp}
src=$1; n=$2; shift 2
case $src in
  A) E="1 keV"; pos="0 0 0 um";   seed=101 ;;
  B) E="3 keV"; pos="0 0 0 um";   seed=102 ;;
  C) E="1 keV"; pos="0 0 245 um"; seed=103 ;;
  *) echo "unknown source $src"; exit 1 ;;
esac
mkdir -p $out
tlim=${TLIM_US:-1}
ta=${TA_LUKE:-0}
lat=${LATTICE:-Al2O3}
tmax=$(python3 -c "print(1.1*$tlim)")
for lam in "$@"; do
  tag=${src}_lam${lam}um
  mac=$out/$tag.mac
  if [ "$lam" = inf ]; then impline="# /sapphire/polaronImpurityMFP not set (off)"
  else impline="/sapphire/polaronImpurityMFP $lam um"; fi
  cat > $mac <<MAC
/control/verbose 0
/run/verbose 0
/random/setSeeds $seed 1
/sapphire/output/prefix $out/$tag
/sapphire/output/steps false
/sapphire/output/tag $tag
/sapphire/maxTime $tmax us
/sapphire/lattice $lat
/run/initialize
/g4cmp/coulombCutoff 20000 um
/g4cmp/polaronMaxTime $tlim us
/g4cmp/polaronTALuke $([ "$ta" = 1 ] && echo true || echo false)
$impline
/sapphire/gunMode hit
/sapphire/hitEnergy $E
/sapphire/hitSigma 1 um
/gun/position $pos
/sapphire/fieldVcm 0 0 0
/run/beamOn $n
MAC
  t0=$(date +%s)
  $SAPPHIRE_EXE $mac > $out/$tag.log 2>&1
  echo "$tag N=$n exit $? wall $(( $(date +%s) - t0 )) s"
done
