# Correlated windows

R 4.6.1 seeds 97101–97120 for null and 97201–97220 for mixed.
Eight independent libraries have relative depth 0.7 to 1.4, a balanced
group and an estimable continuous nuisance term. Sum adjacent NB tiles
into overlapping 100 bp windows. Use 40 blocks of four windows each,
with 50 bp gaps within pairs of blocks and 250 bp between pairs.
Boost every tile in every fifth block threefold in treated samples for
mixed runs. A region is positive if any member is planted. Freeze
membership before testing at gaps 0 and 100. Use fixed dispersion 0.1,
legacy untrended nonrobust QL and Poisson bound. Require exact membership
and BH decisions at 0.05, window and regional probability tolerance
2e-7 plus 2e-5 relative. Record rejected runs and per-replicate regional
FDP (zero for no calls) and power (undefined for null) with Monte Carlo SE
(sample SD divided by square root of completed runs), target ≤0.1.
