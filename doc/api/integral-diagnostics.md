# Integral operation diagnostics

Source: [MQC_Integrals](../../src/mqc_integrals.F03). Build instructions are in
the main [README For Developers section](../../README.md#for-developers).

Define `MQC_INTEGRALS_COUNT` through `MQC_DEV_CPPFLAGS` to collect cumulative
`integer(int64)` counts in the existing analytical overlap engine. Counting
builds support **serial integral calls only**, including shell construction and
external callers. No atomics or locks are added; concurrent use would race.
Runtime module debugging is separate, and nothing prints automatically.

## Stable reporting API

- `MQC_Integrals_CountingEnabled()` returns the linked library's compile-time
  capability as a logical. It is a library procedure, not a client-side parameter.
- `MQC_Integrals_ResetCounters()` clears all counts. Disabled builds do nothing.
- `MQC_Integrals_GetCounters()` returns a value of type `MQC_IntegralCounters`.
  It does not reset anything. The snapshot has a logical `enabled` and the
  integer fields below. They are public value components: modifying the copy
  cannot change the private accumulator.
- `snapshot%print(iOut)` prints that snapshot to an explicit `integer(int64)`
  Fortran output unit. Disabled snapshots print an explicit disabled message.

The type and routines exist in both build modes, so clients/tests do not need
preprocessing. Disabled builds return `enabled=.false.` with all counts zero;
zero counts alone must not be interpreted as evidence that no work happened.
There is no persistent accumulator or counting code in production kernels.
Always pair compatible `.mod` and library files, even with a stable API.

```fortran
program countOverlap
  use iso_fortran_env, only: int64,real64
  use MQC_Integrals
  implicit none
  type(MQC_CGTF) :: shell
  type(MQC_IntegralCounters) :: counts
  real(real64) :: center(3),coefficients(1),exponents(1)
  real(real64),allocatable :: overlap(:,:)

  center = 0.0_real64
  coefficients = 1.0_real64
  exponents = 0.75_real64
  call shell%init(0_int64,center,coefficients,exponents)
  call MQC_Integrals_ResetCounters()
  call MQC_Overlap_CGFT(shell,shell,overlap)
  counts = MQC_Integrals_GetCounters()
  call counts%print(6_int64)
end program countOverlap
```

Reset after basis/shell construction to exclude normalization overlaps; reset
before construction to include them. Copies survive later calls and resets.
Only reset explicitly at measurement boundaries, never inside recursion.

## Counting contract

| Field | One count means |
| --- | --- |
| `nFundamental` | A directional unnormalized `S00` was actually evaluated. |
| `nVRR` | One scalar intermediate was produced by a vertical recurrence expression, regardless of its number of terms. |
| `nHRR` | One scalar intermediate was produced by horizontal recurrence; zero in this engine. |
| `nContraction` | One weighted primitive contribution in a contraction; a length-N dot product counts N. |
| `nShellPairs` | One shell-pair kernel invocation, including normalization when in scope. |
| `nPrimitivePairs` | One primitive-pair loop visit; repeated visits for different Cartesian pairs count separately. |
| `nGaussianProducts` | One actual calculation of Gaussian product constants. |
| `nRecurrenceCalls` | One entry to the recursive evaluator, including base cases and cached returns. |
| `nCacheHits` | An existing validity check satisfied a dependency/request without computing it. Count once at that check, not on each later array access. |

For `S11` from an empty directional cache, the original algorithm calculates
`S01`, which calculates `S00`; it then reuses `S00`. Counts are one fundamental,
two VRRs, three recurrence entries, and one cache hit. A repeated request for
cached `S00` adds one call and one hit but no fundamental. A repeated request
for cached `S11` still recomputes it in the original evaluator, adding one call,
one VRR, and two dependency hits. Instrumentation does not add cache checks.

The closed-form primitive self-normalization routine is not counted as a
directional fundamental. Multiplying x/y/z factors and Cartesian-to-pure
transformations are not VRR, HRR, or contraction contributions under this
contract. Debug output recomputes a contraction dot product and those extra
contributions count; keep debugging off for comparable baseline counts.

For an isolated, single-primitive s-s call after initialization/reset, the
fields in table order are `3,0,0,1,1,1,1,3,0`. For p-s they are
`9,3,0,3,1,3,3,12,0`. These are expectations for the original algorithm;
future optimizations may deliberately reduce the counts. `unitTest13` checks
the reporting API and all nine original recurrence branches in both modes.

The same-basis matrix driver now defaults to `useSymmetry=.true.` and makes
M(M+1)/2 shell-pair calls for M shells. Passing `useSymmetry=.false.` makes M*M
calls using the original traversal. Transpose copies add no integral counts.
Reset after basis construction when comparing these matrix-only counts;
shell initialization still calls its own self-overlap kernel. Single-shell
kernel counts and recurrence scheduling are unchanged.

Counts are algorithmic indicators, not a cost model or timer. There is no
counter-overflow detection; reset scopes before approaching the int64 limit.
Parallel aggregation and additional operator counters are future work.

## Rebuild regression procedure

In a disposable source copy and temporary installation prefix, run the normal
installer with identical compiler/GauOpen settings in this order: flags unset,
`-DMQC_INTEGRALS_COUNT`, then an explicitly empty flag value. Do not delete
objects between runs. At each step:

1. Verify all tests pass and run `examples/Build_Tests/unitTest13 off` or `on`
   to assert the expected linked capability (not merely internal consistency).
2. Inspect compile commands and object/module timestamps to verify rebuilds
   on each transition. Compile a client using the installed module/library
   pair and check its capability too.
3. Verify `.other_libs/build_fcns/default_DEV_CPPFLAGS` contains exactly the
   successful flags, never a persistent opt-in preference.
4. Repeat unchanged flags and verify library source objects are retained.
5. Force configure or compilation to fail, verify the stamp is absent, restore
   valid settings, and verify a subsequent invocation rebuilds successfully.

Also inspect preprocessed source with the macro omitted to confirm no
accumulator references/increments remain in the three instrumented kernels.
Compare numerical outputs against saved uninstrumented references in both
modes. Keep evidence separate from the original baseline.
