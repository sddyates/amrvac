# Hand-off: face-local conduction tests on maths-solar2 (14 December 2026)

**Status, 15 December 2026: done.** Both options are merged into `pfss-ct` (`5ae96412`). The
operator tests are written up in the Development repo, `methods/thermal_conduction/`, and the
restarts in the Analysis repo, `methods/temperature_comb/`. The rest of this note is the plan as
it stood before the runs, with paths brought up to date.

Two jobs remain from the test plan for the face-local options of anisotropic thermal
conduction (`tc_alpha`, `tc_face_kappa` in `&tc_list`, branch `tc-face-local-normal` of the
AMRVAC fork). Steps 1-6 were done on the Mac. Their results are in the Development repo:
`methods/thermal_conduction/tc_face_local.md`.

- **Step 7:** the decay test. A grid-scale T pattern is evolved by conduction alone.
- **Step 8:** two restarts of the 3-D production run from `ct_ra_tests` 0739, one with the
  default options and one with both face-local options. The question is whether the comb
  in the equatorial T slice goes.

## What the options do

- **`tc_alpha`** (default unset, which means 0.85 in 3-D and 0.75 in 2-D, as before).
  - It sets the clamp on the corner-averaged normal gradient: the face gradient times
    [α, 1/α].
  - `tc_alpha = 1` makes the normal gradient the face's own two-point difference.
- **`tc_face_kappa`** (default `.false.`; spherical and stretched grids, Spitzer κ only).
  - It takes κ at a face from the mean T of the two cells across it, instead of the
    average over the 8 cells at each corner.
  - It stops with an error on a uniform Cartesian grid or with `tc_perpendicular`.

With both unset, the code is bit-identical to `pfss-ct` `2f5cfa41`. This was checked on four
spherical cases and on the three schemes of `tests/mhd/thermal_conduction_mhd_2D`.

## Before anything: get the branch to solar2

The branch is on the fork (pushed 15 December 2026). On solar2:

```bash
cd /scratch/sddy1/programs/amrvac       # $AMRVAC_DIR there
git fetch fork
git checkout -b tc-face-local-normal fork/tc-face-local-normal
```

On solar2, `origin` is the official repository and `fork` is the fork. The setup's
`mod_usr.t` needs `pfss-ct` at `2f5cfa41` or later, and this branch is built on
`2f5cfa41`.

## Step 7: decay test (small; minutes)

Setup: `tests/mhd/tc_face_local/` in the fork. The par file is `par/decay3d.par` and the
driver is `run_decay_tests.sh`.

- **Grid and physics:** 32³ spherical; r 1-3, θ 60°-120°, φ 0°-60°.
- **Solver:** `flux_scheme 'nul'`, with B in B0, so only conduction acts.
- **Steps:** dt = 0.01 to t = 2, with a snapshot every 0.1.
- **Runs:** 14 in all, each pattern beside its unperturbed partner.
  - Radial b with constant κ, default against `tc_alpha = 1`.
  - b tilted 30° in r-θ with Spitzer κ, default against both options.
  - Pattern P1 is $(-1)^k h(r)$ in φ, and P2 is $\cos(2\pi k/8)\,h(r)$.
  - Two amplitudes: A_lin 0.03, inside the band the default limiter hides, and 0.3,
    outside it.

```bash
cd $AMRVAC_DIR/tests/mhd/tc_face_local
mkdir -p build3d && cd build3d && ln -sf ../mod_usr.t mod_usr.t
$AMRVAC_DIR/setup.pl -d=3 && make -j 8
cd .. && ./run_decay_tests.sh build3d/amrvac /scratch/sddy1/amrvac/tc_face_local/decay3d 4
```

**What to measure.** For each pattern run, take the pattern
δT(t) = T(pattern) − T(unperturbed), read from the snapshots of the run and of its
partner. Take its amplitude as the projection on the initial pattern,
$a(t) = \sum \delta T\, s\, V / \sum s^2 V$, with $s$ the initial δT. Then:

- With radial b and constant κ, `tc_alpha = 1` is the face-local reference: the operator
  test found it identical to the reference to 2e-12 there. The expected default result,
  from the operator test, is:
  - P1 at A_lin 0.03 does not decay at all;
  - P2 decays at about 0.85 of the reference rate (the [1, 2, 1]/4 smoothing across
    the face, cos²(π/8) = 0.854).
- With the tilted field, compare the default with `both`.

The reading tools are in the Analysis repo:

- `awaves/io/amrvac_single_level.py` reads the snapshots;
- the volumes come from `awaves.analysis.tc_reference.spherical_geometry`;
- `scripts/tc_safety_test.py` shows how T is formed (p/ρ, RR = 1, v = 0, B in B0).

The decay analysis script has not been written yet.

**Run time.** Each run is 200 steps of a 32³ grid. The 480 one-step operator runs took
54 s on one core of the Mac, so the whole step should take a few minutes on any machine.
Copy the output folder back to `~/Work/Data/Awaves/tc_face_local/decay3d` on the Mac.

## Step 8: restarts of the production run from 0739

**Inputs.**

- Snapshot: `CR2269_gauss6.0739.dat` of `ct_ra_tests`.
  - Size: 370,186,336 bytes.
  - t = 123.699 code units, it = 1,468,056.
  - Grid: 192 × 96 × 192 at level 1, in blocks of 16 × 8 × 16.
- Where it is: on the Mac in `~/Work/Data/Awaves/ct_ra_tests/`, and on DIaL-3 in
  `/scratch/dp273/dc-dale2/amrvac/ct_ra_tests/`. Copy it to solar2, for example into
  `/scratch/sddy1/amrvac/ct_ra_tests/`.
- Setup: the simulation repo `2d-global-alfven-waves`, branch `pfss-ct`, with
  `solar_alfven_waves_3d.par`.

**Arms.** Both start from 0739 with identical settings, except for the `&tc_list` options:

| Arm | Output folder | `&tc_list` additions |
|---|---|---|
| A, control | `/scratch/sddy1/amrvac/tc_face_local/restart0739_default/` | none |
| B, face-local | `/scratch/sddy1/amrvac/tc_face_local/restart0739_facelocal/` | `tc_alpha = 1.d0`, `tc_face_kappa = .true.` |

The control arm is needed because a restart can itself change the state near the axis
(ring average, reconstruction). The comparison is arm B against arm A, not arm B against
the continuation of the original run.

**Match the settings of `ct_ra_tests`, not today's par file.**

- **Ring average.** `ct_ra_tests` ran with flat chunks. The par file now has
  `ring_average_rec = 'linear'`. Set `ring_average_rec = 'flat'` and
  `ring_average_ct_rec = 'flat'` in the overlay.
- **Conduction limiter.** `ct_ra_tests` ran with `tc_slope_limiter = 'minmod'`
  (Simon, 15 December 2026), as the par file has now. The overlay states it again, so
  both arms keep it if the par file changes.

**Overlay par file** (read after `solar_alfven_waves_3d.par`, which on solar2 must have its
solar2 `base_filename` line active). Arm B's version adds the two `&tc_list` lines.

```fortran
&filelist
    base_filename = '/scratch/sddy1/amrvac/tc_face_local/restart0739_default/r.'
    restart_from_file = '/scratch/sddy1/amrvac/ct_ra_tests/CR2269_gauss6.0739.dat'
    autoconvert = .false.
/
&stoplist
    reset_time = .false.
    reset_it = .false.
    time_max = 125.3729   ! 0739 + 10 outputs of 0.1673866
/
&savelist
    dtsave_dat = 1.673865789222732d-1
    ditsave_log = 100
/
&tc_list
    tc_slope_limiter = 'minmod'   ! as ct_ra_tests
/
&ring_average_list
    ring_average_rec = 'flat'
    ring_average_ct_rec = 'flat'
/
```

`base_filename` in the overlay replaces the solar2 line by concatenation, so remove or
empty the solar2 line in `solar_alfven_waves_3d.par` first. Otherwise the two are joined.
Make each output folder with `mkdir -p` first, and keep its path short (AMRVAC cuts the
`.log` name at 80 characters).

```bash
cd ~/.../2d-global-alfven-waves          # the setup, built against the branch
make -j 8                                 # after $AMRVAC_DIR is on tc-face-local-normal
mkdir -p /scratch/sddy1/amrvac/tc_face_local/restart0739_{default,facelocal}
nohup mpirun -np 12 ./amrvac -i solar_alfven_waves_3d.par restart_default.par \
    > restart0739_default.out 2>&1 &
nohup mpirun -np 12 ./amrvac -i solar_alfven_waves_3d.par restart_facelocal.par \
    > restart0739_facelocal.out 2>&1 &
```

Rebuild the setup after switching branches, and run `make allclean` first if a build was
interrupted. A setup built before the switch has no `tc_alpha` in its namelist and would
stop when it reads the overlay.

**Run time (estimate, not measured on solar2).**

- The Mac's 50-step restarts from 0739 took 4.78 s per step on 8 processes (flat chunks;
  2.78e5 cell updates /s/core).
- Δt ≈ 8.4e-5, so one output of 0.1674 is about 2,000 steps.
- At the Mac's rate, 10 outputs per arm take about 27 h. On 12 solar2 cores each, expect
  something of that order.
- Read the real rate from the `.log` ("Cell_Updates /second/core") after the first few
  hundred steps. If it is much slower, stop at 5 outputs.
- One output is about 1000 s of physical time (unit time ≈ 5950 s), so 10 outputs cover
  about 10 ks. That is one comb burst in the video (5-20 ks bursts).

**What to measure.** Copy the last snapshot of each arm back to the Mac (the highest
`r.NNNN.dat` in each folder) and run `scripts/comb_snapshot_check.py` of the Analysis repo
on it. The script uses `q_r = 1.0413717608356552`.
The null case stays `ct_ra_tests` 0000.

```bash
python scripts/comb_snapshot_check.py --run-dir <arm folder on the Mac> --prefix r. \
    --snapshot NNNN --tag restart0739_default_NNNN      # and _facelocal_ for arm B
```

- Compare the φ-alternation amplitude |ε_φ|/T on the equatorial rows 47 and 48 at r = 4-8
  between arms A and B. In 0739 its median was 7.6e-5 and its 95th percentile 1.15e-3.
- Compare the φ power spectrum near m = 96.
- Look at the narrow hot rays at φ ≈ 20° and 200°, where |ε|/T reaches 0.5-1 % in 0739.
- Read the STS cycles per step from `dt_diag.log` in both arms. The options change the
  operator, not the explicit limit, so they should match.

**What would count against the face-local normal flux being the cause.** Arm B keeps the
φ alternation at the level of arm A (median and 95th percentile within 20 % of arm A after
10 outputs). Simon agreed this criterion on 15 December 2026, before the run.

**The MC pair.** The same two arms with `tc_slope_limiter = 'MC'`, the limiter with which
Simon sees the comb most clearly, are set up for DIaL-3 as `default_mc` and `facelocal_mc`
(`tests/tc_face_local/` of the simulation repo). The same criterion applies, `facelocal_mc`
against `default_mc`. Simon agreed this on 15 December 2026, before those runs. Arms are
compared only within one machine.

## Files

- Fork, branch `tc-face-local-normal` (committed and pushed 15 December 2026):
  - `src/physics/mod_thermal_conduction.t` and `src/mhd/mod_mhd_phys.t`;
  - `tests/mhd/tc_face_local/`: `mod_usr.t`, `par/op3d.par`, `par/op2d.par`,
    `par/ring2d.par`, `par/front3d.par`, `par/decay3d.par`, `run_operator_sweep.sh`,
    `run_safety_tests.sh`, `run_decay_tests.sh` and this note.
- Development repo: `thermal_conduction/` (the reference solutions, `scripts/` and `tests/`) and
  `methods/thermal_conduction/`.
- Analysis repo: `awaves/io/amrvac_single_level.py`, `scripts/comb_*.py` and
  `methods/temperature_comb/`.
