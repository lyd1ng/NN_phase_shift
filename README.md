# NN Phase Shift
This project implements a direct inversion of the Lippmann-Schwinger equation to obtain the on-shell
K-matrix and therefor the phase-shifts of a scattering process.
The code accepts the defacto-standard Hebeler *.dat and Miyagi *.bin input files
for pp-, np, nn-interactions in a relative momentum partial wave basis.

# Theory / Documentation
See phase_shift_code.pdf for a full documentation.

# How to use
```
usage: phase_shift [-h] --S S --L1 L1 --L2 L2 --J J --Tz TZ --Lambda LAMBDA --epsilon EPSILON [--minE MINE] [--maxE MAXE] [--mindelta MINDELTA] [--maxdelta MAXDELTA] [--with_plot] path

Computes the uncoupled phase shift by solving the Lippmann-Schwinger equation.
The code accepts both Hebelers *.dat as well as Miyagis *.bin input file format.

If the *.dat file ending is detected the specified path can either point
directly to the interaction file (not recommended) or be a path template
containing the variables {S}, {J}, {T}, {Tz}, {L1}, {L2} which are set
through the specified arguments. This is consistent with the use for Miyagis
binary files.

positional arguments:
  path                 For binary files: direct filename, for data files a filename template is recommended

options:
  -h, --help           show this help message and exit
  --S S                Spin quantum number
  --L1 L1              L1 quantum number
  --L2 L2              L2 quantum number
  --J J                J quantum number
  --Tz TZ              z-projection of T (-1: pp, 0: np, 1:nn)
  --Lambda LAMBDA      Cutoff parameter (not to be mistaken with lambda)
  --epsilon EPSILON    Epsilon offset for pole subtraction
  --minE MINE          Minimal energy to be plotted
  --maxE MAXE          Maximal energy to be plotted
  --mindelta MINDELTA  Minimal phase shift to be plotted
  --maxdelta MAXDELTA  Maximal phase shift to be plotted
  --with_plot          Plot the interaction matrix
```
