# PHOKHARA 10.0

The PHOKHARA 10.0 Monte Carlo event generator, as distributed in
`PH10.0.tar.gz`, with the build set up to compile on any Linux machine with a
recent GCC. The program description is in `phokhara10.0.pdf`.

## Requirements

- Linux on x86-64 (the bundled CERNLIB archives are prebuilt for it)
- `gcc`, `g++`, `gfortran` and GNU `make` (tested with GCC 11.4)

## Quick start

```bash
cd eemmg-lib
make
cd ..
make phokhara
./phokhara
```

`LD_LIBRARY_PATH` does not need to be set: the library paths are stored in the
executable. Because those paths are absolute, rebuild (`make clean && make phokhara`)
if you move the repository.

PHOKHARA reads `input_10.0.dat`, `const_and_model_paramall10.0.dat` and
`seed.dat` from the current directory and writes its results to `phokhara.out`.

The `input_10.0.dat` shipped with the code selects channel 2 (2pi0 pi+ pi-) with
"full NLO" switched on, a combination the program rejects at start-up with
`nlo2=1 allowed only for 2pi mode (pion=1)`. Set "full NLO" to 0, or select
channel 1 (pi+ pi-), before running.

If `eemmg-lib` already contains libraries built somewhere else (for example the
prebuilt ones from the original tarball), rebuild them first:

```bash
cd eemmg-lib && make clean && make
```

## Detailed instructions

1. **Random number generator.** PHOKHARA uses RANLUX (`ranlxd.c`, by
   M. Lüscher). Its description is in the notes "User's guide for ranlxs and
   ranlxd v3.0" and "Algorithms used in ranlux v3.0", cited at the top of
   `ranlxd.c`. They are not included in this distribution.

2. **Libraries.** The loop-integral and amplitude libraries (QCDLoop, PJFry,
   eemmg5, ...) are built by running `make` in `eemmg-lib`. `Makefile.inc` is
   set up for gcc + gfortran; for other compilers (ifort, g77) see
   `eemmg-lib/README`. The libraries find each other in their own directory, so
   the `LD_LIBRARY_PATH` step described in `eemmg-lib/README` is not needed.

3. **CERNLIB.** `eemmg-lib/cernlib` contains static copies of `mathlib`,
   `packlib` and `kernlib`. PHOKHARA only needs the gamma function `DGAMMF`
   from `mathlib`, which depends on the other two. To use a CERNLIB installed
   elsewhere, pass its directory: `make phokhara CERNDIR=/path/to/cernlib`.

4. **`make phokhara`** compiles and links all PHOKHARA 10.0 ingredients. The
   `eemmg-lib` location can be overridden with `make phokhara LIBDIR=/path/to/eemmg-lib`.

5. **`make test`** first builds and runs `testlxf`, which tests the random
   number generator and should print 48 numbered lines reading
   `Test passed 0.0`, and then runs the test suite (item 7). `make testrng`
   runs only the first part.

6. **Seeds.** PHOKHARA reads the RANLUX state (105 integers) from `seed.dat`.
   `make seed_prod` builds `seed_prod`, which writes a new `seed.dat`. It will
   not overwrite an existing `seed.dat`, and it always produces the same state
   unless the seed in its call `rlxdinit(1,32767)` is changed.

7. **Test suite.** `make testsuite` builds PHOKHARA and runs
   `test/testscript` on it. The script runs PHOKHARA in each of the 119
   `test/mode_*` configurations and compares the output with the stored result
   `test/mode_*/output/histograms_control.out`. To test another executable, pass
   it to the script: `test/testscript /path/to/phokhara` (without an argument it
   uses `test/phokhara`, a prebuilt executable that does not run on current
   systems).

   The comparison is done by `test/compare_output.sh`. It skips the header of
   `phokhara.out` (input parameters, notices and warnings) and requires every
   number that follows (histograms, event counts, cross sections) to agree with
   the stored result within a relative tolerance of 1e-8; this absorbs
   rounding differences between compilers in the last printed digit. Any other
   change, including an added or missing line in that part, is a failure.

   This takes about two minutes, and all modes should pass. Failed modes are
   copied to `test/fail.<mode>`, with the list of differences in
   `differences.txt`; the script exits with status 1 if any mode fails. After a
   change that is meant to modify results, regenerate the stored result of each
   affected mode by copying the new `phokhara.out` to
   `test/mode_*/output/histograms_control.out`, and say in the commit which
   change made it necessary.

8. **Description.** Read `phokhara10.0.pdf` (source: `phokhara10.0.tex`).

9. **RadioMonteCarLow 2 cuts.** `rmcl2_cuts.F` holds the event selections of
   the RadioMonteCarLow 2 (Strong2020) scenarios. They are applied to every
   event after `testcuts` (`rmcl2_testcuts`). The scenario is chosen when
   building:

   ```bash
   make RMCL2=KLOE-SA   # -> phokhara_KLOE-SA
   make rmcl2           # -> phokhara_CMD phokhara_KLOE-SA phokhara_KLOE-LA phokhara_B phokhara_BES3
   ```

   Plain `make` builds `phokhara`, which applies no RMCL2 cut, so results and
   the test suite are unchanged. An RMCL2 executable prints `RMCL2 cuts: <scenario>`
   at the first event, on the screen and in `phokhara.out`. Polar angles are
   measured from the e⁻ beam (−z). Particles 6 and 7 are μ⁺/π⁺ and μ⁻/π⁻. The
   cuts are those of RadioMonteCarLow 2:

   | scenario | √s | channel (`ph0`) | cuts |
   |---|---|---|---|
   | `CMD` | 0.7 GeV | μ⁺μ⁻, π⁺π⁻ (1) | 1 < θ_avg < π−1 rad, \|p⃗±\| > 0.45 E_beam, ξ = \|θ₊+θ₋−π\| < 0.25 rad, Δφ = \|\|φ₊−φ₋\|−π\| < 0.15 rad |
   | `KLOE-SA` | 1.02 GeV | μ⁺μ⁻γ, π⁺π⁻γ (0) | 50° < θ± < 130°, \|p_z±\| > 90 MeV or p_T± > 160 MeV; θ of −(p⃗₊+p⃗₋) < 15° or > 165°; 0.35 < M²_XX < 0.95 GeV² |
   | `KLOE-LA` | 1.02 GeV | μ⁺μ⁻γ, π⁺π⁻γ (0) | the same tracks; a photon with 50° < θ_γ < 130°, E_γ > 20 MeV; 0.10 < M²_XX < 0.85 GeV² |
   | `B` | 10 GeV | μ⁺μ⁻γ, π⁺π⁻γ (0) | 0.65 < θ± < 2.75 rad, \|p⃗±\| > 1 GeV; γ⁽ʰ⁾ = the hardest photon with 0.6 < θ_γ < 2.7 rad, E_γ > 3 GeV; angle(γ⁽ʰ⁾, −(p⃗₊+p⃗₋)) < 0.3 rad; M_XXγ⁽ʰ⁾ > 8 GeV |
   | `BES3` | 4 GeV | μ⁺μ⁻γ, π⁺π⁻γ (0) | \|cos θ±\| < 0.93, p_T± > 0.3 GeV; a photon is accepted with \|cos θ_γ\| < 0.8 and E_γ > 25 MeV, or 0.86 < \|cos θ_γ\| < 0.92 and E_γ > 50 MeV; exactly one accepted photon with E_γ > 0.4 GeV |

   The input card sets √s, and its own cuts must not cut into the scenario.
   Use 0–180° for the photon and track angles and 0 for the
   hadrons(muons)-γ mass. The card's minimal photon energy must be below every
   photon the scenario keeps. For example, use 0 for `CMD`, 0.02 GeV for KLOE,
   1 GeV for `B` and 0.1 GeV for `BES3`. The M²_XX range can be the scenario's
   (KLOE) or open.

   The cuts follow P. Petit Rosas's Strong2020 implementation
   (github.com/paupetitrosas/PHOKARA_10.0). Their definitions are aligned with
   those of the CEEX Monte Carlo, against which they were checked.

    **Histograms.** A scenario build also writes `rmcl2_histograms.dat`, the
    scenario's distributions with CEEX's names, ranges, bins and definitions
    (CEEX `SCRIPTS/ANALYSIS/Histo.f`, `Variables.f`). The format is CEEX's: a
    line ` Histogram:<name>`, then per bin `x_low x_high dσ/dx error` in nb
    per unit of x, then ` Integral = σ in the range`. They are filled with
    the weights of PHOKHARA's MC-integrand histograms (second run). As for
    those, each photon multiplicity is averaged over its own trials and the
    multiplicities are added, so a histogram that covers the whole
    acceptance integrates to `sigma_MC`. An event-by-event check with 2M
    random events per scenario, pions and muons, found no bin that differs
    from CEEX's own fill.

10. **RadioMonteCarLow 2 pion form factor.** For π⁺π⁻ (channel 1), the input
    card's `FF_pion` switch also accepts:

    * `3`: the RadioMonteCarLow 2 (Strong2020) F_π (`fpi_rmcl2.f`): a
      Gounaris–Sakurai ρ with ω and φ mixing and three excited ρ's. It already
      contains the vacuum polarisation, so it requires `ivac = 0` (PHOKHARA
      stops otherwise). Use it with `f0_model = 2` (no f0) for the RMCL2
      scenarios.
    * `-1`: point-like pions, F_π = 1.

    Both follow P. Petit Rosas's `FF_pion = 3` and `-1`. `fpi_rmcl2.f` is the
    F_π of the CEEX Monte Carlo (`SCRIPTS/fpi.f90`) in GeV, also defined below
    the ππ threshold; the two agree to 1e-14 for −1 < q² < 100 GeV².

11. **GVMD.** P. Petit Rosas's generalised vector-meson dominance (GVMD) for
    π⁺π⁻γ at NLO, from arXiv:2603.13171, as in his code's final version
    (9a842dd, "GVMD final sync"):

    * `FF_pion = 4`: the GVMD form factor (`gvmd_ff.f`). It is the sum of ρ, ρ′
      and ω, F(q²) = Σ a_v Λ_v/(Λ_v − q²) with Λ_v = m_v² − i m_v Γ_v.
    * `gvmd`: GVMD in the two-photon-exchange loops (`gvmd/`). The switch is
      an optional line after the closing dashed line of the input card:

      ```
      -----------------------------------------------------------
      2             ------------- gvmd: no(0), ISR(1), ISR+FSR(2)
      ```

      Without that line, gvmd = 0, so existing cards are unchanged.
      `gvmd = 1, 2` requires `pion = 1`, `FF_pion = 4`, `nlo = nlo2 = 1` and
      `ph0 = 0`.

    The loops use the [COLLIER](https://collier.hepforge.org) library, so
    they are built only on request:

    ```
    make GVMD=1 COLLIER=/path/to/collier   # needs include/collier.mod, lib/libcollier.so
    make GVMD=1 COLLIER=/path/to/collier rmcl2
    ```

    COLLIER must have been built with the same gfortran. Compiling the
    `gvmd/cof*.f90` files takes up to 2.6 GB of memory and over a minute
    each, so don't build them with a high `-j` on a small machine. A build
    without `GVMD=1` stops any run that asks for `gvmd = 1, 2`.

    The parameters are those of CEEX's `CEEX_GVMD_SET=phk_final`. Run CEEX
    with `CEEX_FPI=gvmd` to put the same form factor on its trees.

## Troubleshooting

At start-up the FF library may print

```
ffopen: error: could not open /home/<user>/.config/ff/fferr.dat
fferr:  warning cannot open fferr.dat with error texts
```

This is harmless. To silence it, copy the message files:

```bash
mkdir -p ~/.config/ff
cp eemmg-lib/ff/fferr.dat eemmg-lib/ff/ffwarn.dat ~/.config/ff/
```
