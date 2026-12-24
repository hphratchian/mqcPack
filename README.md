[![Linux Ubuntu Tests](https://github.com/MQCPack/mqcPack/actions/workflows/linux.yml/badge.svg)](https://github.com/MQCPack/mqcPack/actions/workflows/linux.yml)
[![MacOS Tests](https://github.com/MQCPack/mqcPack/actions/workflows/macos.yml/badge.svg)](https://github.com/MQCPack/mqcPack/actions/workflows/macos.yml)
<pre>
   **************************************************************************
   **************************************************************************
   **                                                                      **
   **   /$$      /$$ /$$$$$$  /$$$$$$ /$$$$$$$                  /$$        ** 
   **  | $$$    /$$$/$$__  $$/$$__  $| $$__  $$                | $$        **
   **  | $$$$  /$$$| $$  \ $| $$  \__| $$  \ $$/$$$$$$  /$$$$$$| $$   /$$  ** 
   **  | $$ $$/$$ $| $$  | $| $$     | $$$$$$$|____  $$/$$_____| $$  /$$/  **
   **  | $$  $$$| $| $$  | $| $$     | $$____/ /$$$$$$| $$     | $$$$$$/   **
   **  | $$\  $ | $| $$/$$ $| $$    $| $$     /$$__  $| $$     | $$_  $$   **
   **  | $$ \/  | $|  $$$$$$|  $$$$$$| $$    |  $$$$$$|  $$$$$$| $$ \  $$  **
   **  |__/     |__/\____ $$$\______/|__/     \_______/\_______|__/  \__/  **
   **          \__/                                                        **
   **                                                                      **
   **                 The Merced Quantum Chemistry Package                 **
   **                              (MQCPack)                               **
   **                           Version 26.12.0                            **
   **                          December 24, 2026                           **
   **                                                                      **
   **                                                                      **
   ** Written By:                                                          **
   **    Lee M. Thompson, Xianghai Sheng, Andrew D. Mahler, Dave Mullally  **
   **    and Hrant P. Hratchian                                            **
   **                                                                      **
   **                                                                      **
   **************************************************************************
   **************************************************************************
</pre>                                                                      

The MQC package is a library containing objects and procedures to streamline develoments 
of quantum chemical methodologies. MQC is built using object-orientated Fortran and has 
three key features.  

1. Algebra

MQC has a number of mathematical objects that are designed to hide away and automate 
manipulation of arrays. Arrays can be packed for efficient memory use and used for 
operations completely transparently to the user. Furthermore, there is no need to type 
arrays, as this can be manipulated on the fly. Arrays carry their own procedures, and 
use underlying lapack routines for efficiency. See the documentation for more 
information, but as an example: 

	scalar = vector%pop()   
	
removes the value from the end of a vector and returns it to scalar,  

	call matrix%eigensystem(metric,eigenvalues,rightvectors)  
	
computes the generalized eigenequation of the matrix given the metric matrix and returns 
the eigenvalues and the right eigenvectors (you can return the left eigenvectors as well 
if you wish, or just the left eigenvectors, or neither set of eigenvectors). MQC can 
deal with integer, real and complex arrays. 

2. Quantum chemistry 

MQC has objects that built over algebra objects designed specifically for quantum 
chemistry calculations. The most developed set of objects are the EST objects. This can 
work out whether you have a restricted, unrestricted or general spin framework and store 
the spin blocks as makes sense, it can automatically determine how to multiply different 
objects or carry out manipulations. Procedure interfaces allow you to use these objects 
just like normal matrices or take advantage of their higher-level organization.  

3. Interfacing with QM codes

A key feature of MQC is that it makes interacting with a range of computational 
chemistry codes entirely seamless. By having interfaces with different code APIs, MQC is 
able to fill the quantum chemistry objects and pass them back out in a manner that is 
completely transparent to the user. Thus, regardless regardles of what your favorite 
software is, your program will work without any modifications. 
 
# Getting Started

## Prerequisites
  + Required Software:
	 - autotools (only for developers)
	 - BLAS
	 - LAPACK library
         - gcc v8 or newer
         - gfortran v8 or newer, or pgfortran v19 or newer
  + Optional Software:
	 - gauopen
	 - Gaussian 16 or higher

## Installing

The interactive installer remains available:

```sh
./mqc_install
```

Enable MatrixFile support with the external GauOpen source directory and the
currently supported 8-byte integer ABI. The build compiles the unmodified
`qcmatrix.F` and `qcmatrixio.F` files directly with isolated legacy-source
flags. Configure identifies the supported public or frontier GauOpen API from
the selected sources:

```sh
./configure --prefix=/path/to/install \
  --with-gauopen=/path/to/gauopen \
  --with-gauopen-integer-bytes=8
make MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
make check MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
make install MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
```

The default `--with-gauopen-api=auto` can be replaced by
`--with-gauopen-api=public` or `--with-gauopen-api=frontier` after verifying
the source interface. Public GauOpen supports numerical MatrixFile records but
does not provide character-record routines; MQCPack character FAF operations
therefore terminate with an explicit unsupported-feature diagnostic. Frontier
GauOpen provides the `TypeA` and character-buffer interface used for character
scalar and fixed-width-vector FAF records. To prevent positive `TypeA` records
from being silently treated as integers, the public profile also rejects
frontier version-3 FAF files.

Use `--without-gauopen` for a FormChk-only configuration; that path does not
need the GauOpen sources and produces a library that can link and use
the `MQC_Gaussian` formatted-checkpoint interface. MatrixFile types remain
available at compile time for shared source compatibility, but a MatrixFile
operation reports that GauOpen support was not configured and terminates.
A Git checkout may need
`autoreconf --install` once to generate `configure`; release source archives
normally include generated Autotools files.

# License
  This project is licensed under the Apache License - see the LICENSE file for details

# For Developers

Optional compile-time instrumentation is selected with `MQC_DEV_CPPFLAGS`, a
space-separated list of preprocessor options. Unset or empty means the standard
build. These flags are appended to MQCPack's existing compiler/interface flags;
external GauOpen sources keep their separate flags. No additional installer
questions are introduced.

| Supported developer macro | Allowed definitions | Default | Behavior and restrictions |
| --- | --- | --- | --- |
| `MQC_INTEGRALS_COUNT` | `-DMQC_INTEGRALS_COUNT` or `-DMQC_INTEGRALS_COUNT=1`; omit to disable | Off | Count analytical overlap work; cumulative until reset. Counting builds require serial integral calls, including calls from external programs. |

This table lists all supported developer-selectable macros. Compiler and
interface macros (`GNU`, `PGI`, `INTEL`, `FORMCHK`, `MATRIXFILE`, and
`MQC_GAUOPEN_API_*`) are managed by configure; do not override them through this
variable. The C utility's source-local `DEBUG` definition is not a supported
developer build option. Runtime `MQC_Integrals_DEBUG` is independent of counting.

The counting switch tests whether the macro is **defined**:
`-DMQC_INTEGRALS_COUNT=0` still enables it. Omit the definition to disable it.

```sh
# Standard build, provided MQC_DEV_CPPFLAGS is not already set.
./mqc_install

# Enable counting for this invocation.
env MQC_DEV_CPPFLAGS="-DMQC_INTEGRALS_COUNT" ./mqc_install

# Disable optional flags even if inherited from the shell.
env MQC_DEV_CPPFLAGS="" ./mqc_install
```

For persistent shell settings:

```tcsh
setenv MQC_DEV_CPPFLAGS "-DMQC_INTEGRALS_COUNT"
./mqc_install
unsetenv MQC_DEV_CPPFLAGS
```

```bash
export MQC_DEV_CPPFLAGS="-DMQC_INTEGRALS_COUNT"
./mqc_install
unset MQC_DEV_CPPFLAGS
```

Multiple supported definitions can be space-separated inside the quoted value
as more features are added. Unsetting the variable affects future builds; it
does not change an already compiled or installed library. Rebuild/reinstall to
change modes, and use matching compiler-built `.mod` files and libraries.

The installer compares the requested flags with the last successful installer
build. Changed flags, a missing stamp, or an interrupted/failed build cause a
clean rebuild of library and test artifacts. The stamp describes the build,
not a saved preference: enabling counting once does not enable it for later
ordinary invocations. A direct configure invocation invalidates the installer
stamp in that build directory. Manual configure/make workflows must use a
**clean or fresh build tree whenever preprocessor flags change**; make alone
does not detect changed compiler options. For example, in a fresh source copy:

```sh
autoreconf --install
env FC=gfortran CC=gcc FCFLAGS="-g -O2" \
  MQC_DEV_CPPFLAGS="-DMQC_INTEGRALS_COUNT" \
  ./configure --prefix=/path/to/diagnostic-install --without-gauopen
make MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
make check MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
make install MQC_LAPACK="-llapack" MQC_BLAS="-lblas"
```

For a GauOpen build, replace `--without-gauopen` with `--with-gauopen=DIR`
and `--with-gauopen-integer-bytes=8`, as described above. Keep diagnostic and
production installation prefixes separate when comparing builds.

`MQC_Integrals` provides the same reporting API in both build modes:

```fortran
use iso_fortran_env, only: int64,real64
use MQC_Integrals
implicit none
type(MQC_CGTF) :: shell
type(MQC_IntegralCounters) :: counts
real(real64),allocatable :: overlap(:,:)

call shell%init(0_int64,[0.0_real64,0.0_real64,0.0_real64], &
  [1.0_real64],[0.75_real64])
! Exclude the normalization overlaps performed during shell construction.
call MQC_Integrals_ResetCounters()
call MQC_Overlap_CGFT(shell,shell,overlap)
counts = MQC_Integrals_GetCounters()
call counts%print(6_int64)
```

Call `MQC_Integrals_CountingEnabled()` to query the linked library's capability.
`MQC_Integrals_ResetCounters()` clears the accumulated counts;
`MQC_Integrals_GetCounters()` returns an independent snapshot without resetting.
A disabled build returns `enabled=.false.` and zero counts, and printing says
counting is disabled. Production integral kernels contain no counting increments,
runtime counting checks, or counting synchronization, and no persistent counter
instance is allocated. See [integral diagnostics](doc/api/integral-diagnostics.md)
for exact count meanings and a complete usage example.

Counts measure algorithmic work, not FLOPs or elapsed time. Collect counts in a
diagnostic build and timings in an optimized build with counting disabled.
Do not interpret fewer counted operations as proof of a wall-time improvement.
