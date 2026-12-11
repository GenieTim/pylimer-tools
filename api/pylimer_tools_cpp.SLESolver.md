# SLESolver

### *class* pylimer_tools_cpp.SLESolver(\*values)

Bases: [`Enum`](https://docs.python.org/3/library/enum.html#enum.Enum)

Solver for sparse linear equation systems.

Notes on `METAL_CG` (Apple Silicon GPU):
: Beneficial for large 3D polymer networks (N_links >= 15,000-30,000) at moderate tolerances (`residual_reduction >= 1e-6`), delivering ~1.4x-3.3x speedup over CPU `CONJUGATE_GRADIENT` via float32 3D-block Jacobi-preconditioned CG. For smaller networks or tighter tolerances (`< 1e-6`), CPU `CONJUGATE_GRADIENT` (or `ACCELERATE_LDLT` on small/medium networks) is recommended; `METAL_CG` automatically polishes in CPU float64 if the float32 residual floor is insufficient.

### Attributes Summary

| [`ACCELERATE_LDLT`](#pylimer_tools_cpp.SLESolver.ACCELERATE_LDLT)                               |    |
|------------------------------------------------------------------------------------------------|----|
| [`ACCELERATE_LLT`](#pylimer_tools_cpp.SLESolver.ACCELERATE_LLT)                                |    |
| [`AMG_PCG`](#pylimer_tools_cpp.SLESolver.AMG_PCG)                                       |    |
| [`AUTO`](#pylimer_tools_cpp.SLESolver.AUTO)                                          |    |
| [`BICGSTAB`](#pylimer_tools_cpp.SLESolver.BICGSTAB)                                      |    |
| [`BICGSTAB_DIAGONALIZED`](#pylimer_tools_cpp.SLESolver.BICGSTAB_DIAGONALIZED)                         |    |
| [`BICGSTAB_IDENTITY`](#pylimer_tools_cpp.SLESolver.BICGSTAB_IDENTITY)                             |    |
| [`BICGSTAB_INCOMPLETE_LU`](#pylimer_tools_cpp.SLESolver.BICGSTAB_INCOMPLETE_LU)                        |    |
| [`CONJUGATE_GRADIENT`](#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT)                            |    |
| [`CONJUGATE_GRADIENT_DIAGONALIZED`](#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT_DIAGONALIZED)               |    |
| [`CONJUGATE_GRADIENT_IDENTITY`](#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT_IDENTITY)                   |    |
| [`CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY`](#pylimer_tools_cpp.SLESolver.CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY)        |    |
| [`DEFAULT`](#pylimer_tools_cpp.SLESolver.DEFAULT)                                       |    |
| [`GRADIENT_DESCENT`](#pylimer_tools_cpp.SLESolver.GRADIENT_DESCENT)                              |    |
| [`GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG`](#pylimer_tools_cpp.SLESolver.GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG)        |    |
| [`GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM`](#pylimer_tools_cpp.SLESolver.GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM)    |    |
| [`GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT`](#pylimer_tools_cpp.SLESolver.GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT)       |    |
| [`LEAST_SQUARES_CONJUGATE_GRADIENT`](#pylimer_tools_cpp.SLESolver.LEAST_SQUARES_CONJUGATE_GRADIENT)              |    |
| [`LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED`](#pylimer_tools_cpp.SLESolver.LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED) |    |
| [`LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY`](#pylimer_tools_cpp.SLESolver.LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY)     |    |
| [`METAL_CG`](#pylimer_tools_cpp.SLESolver.METAL_CG)                                      |    |
| [`SIMPLICIAL_LDLT`](#pylimer_tools_cpp.SLESolver.SIMPLICIAL_LDLT)                               |    |
| [`SIMPLICIAL_LLT`](#pylimer_tools_cpp.SLESolver.SIMPLICIAL_LLT)                                |    |
| [`SPARSE_LU`](#pylimer_tools_cpp.SLESolver.SPARSE_LU)                                     |    |
| [`SPARSE_QR`](#pylimer_tools_cpp.SLESolver.SPARSE_QR)                                     |    |

### Attributes Documentation

#### ACCELERATE_LDLT *= 7*

#### ACCELERATE_LLT *= 6*

#### AMG_PCG *= 23*

#### AUTO *= 1*

#### BICGSTAB *= 15*

#### BICGSTAB_DIAGONALIZED *= 16*

#### BICGSTAB_IDENTITY *= 17*

#### BICGSTAB_INCOMPLETE_LU *= 18*

#### CONJUGATE_GRADIENT *= 8*

#### CONJUGATE_GRADIENT_DIAGONALIZED *= 9*

#### CONJUGATE_GRADIENT_IDENTITY *= 10*

#### CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY *= 11*

#### DEFAULT *= 0*

#### GRADIENT_DESCENT *= 19*

#### GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG *= 21*

#### GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM *= 22*

#### GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT *= 20*

#### LEAST_SQUARES_CONJUGATE_GRADIENT *= 12*

#### LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED *= 13*

#### LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY *= 14*

#### METAL_CG *= 24*

#### SIMPLICIAL_LDLT *= 3*

#### SIMPLICIAL_LLT *= 2*

#### SPARSE_LU *= 4*

#### SPARSE_QR *= 5*
