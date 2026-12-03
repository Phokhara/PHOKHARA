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

5. **`make test`** builds and runs `testlxf`, which tests the random number
   generator. It should print 48 numbered lines reading `Test passed 0.0`.

6. **Seeds.** PHOKHARA reads the RANLUX state (105 integers) from `seed.dat`.
   `make seed_prod` builds `seed_prod`, which writes a new `seed.dat`. It will
   not overwrite an existing `seed.dat`, and it always produces the same state
   unless the seed in its call `rlxdinit(1,32767)` is changed.

7. **Test suite.** `test/testscript` runs PHOKHARA in each of the 119 `test/mode_*`
   configurations and compares the histograms with stored results. It uses the
   executable `test/phokhara`, and the prebuilt one shipped there does not run on
   current systems, so copy your build in first:

   ```bash
   cp phokhara test/
   test/testscript
   ```

   This takes about two minutes. With GCC 11.4, 117 modes pass; `mode_mu17` and
   `mode_mu32` differ from the stored results in the 10th significant digit of
   one histogram bin. Failed modes are copied to `test/fail.<mode>` for comparison.
   Copying the executable modifies the tracked `test/phokhara`; restore it with
   `git checkout test/phokhara`.

8. **Description.** Read `phokhara10.0.pdf` (source: `phokhara10.0.tex`).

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
