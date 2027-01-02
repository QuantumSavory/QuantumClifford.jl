# QuantumClifford Tests

The root test suite uses ParallelTestRunner. Run commands from the package root. Positional arguments select tests by prefix. With no arguments the runner selects `general`.

The standard selectors are:

- `general`, including QEC, Oscar, and Python-decoder tests
- `slow`, including `slow/ecc/oscar` on supported hosts
- `jet`
- `KernelAbstractions/CUDA`
- `KernelAbstractions/ROCm`
- `KernelAbstractions/OpenCL`

Tests under `oscar/` require Oscar. Tests under `generic/` run with or without Oscar. The runner uses the Oscar project for both groups when supported.

Instantiate the root workspace first so that the tests use the local QECCore. The runner prepares the standalone projects required by the selected tests. Workers inherit the parent Julia thread count. CI uses two threads per process.

```sh
export JULIA_NUM_THREADS=2
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Run a complete CPU group or a narrower prefix:

```sh
julia --project=test test/runtests.jl general
julia --project=test test/runtests.jl slow
julia --project=test test/runtests.jl jet
julia --project=test test/runtests.jl general/ecc
julia --project=test test/runtests.jl general/ecc/generic
```

GPU groups must run serially because each file owns its backend worker:

```sh
julia --project=test test/runtests.jl --jobs=1 KernelAbstractions/CUDA
julia --project=test test/runtests.jl --jobs=1 KernelAbstractions/ROCm
julia --project=test test/runtests.jl --jobs=1 KernelAbstractions/OpenCL
```

Use `--list` to inspect the discovered tests without running them:

```sh
julia --project=test test/runtests.jl --list
```
