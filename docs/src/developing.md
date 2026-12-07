# Developer instructions

## Running the tests

To run the test suite from the root directory of the package, use

```shell
julia --project=. -e 'using Pkg; Pkg.test()'
```

The Reactant tests run if Reactant is part of the test environment. CI adds it to `test/Project.toml` with the script `.github/enable-reactant-tests.jl` on the platforms that Reactant supports. To run these tests locally, run that script before the tests, and don't commit the change it makes.

The CUDA tests need a CUDA GPU and are not part of the default test suite. To run them, use Julia v1.11 or later and run

```shell
julia --project=test/cuda -e 'using Pkg; Pkg.instantiate()'
julia --project=test/cuda test/cuda/runtests.jl
```

in the root directory of the package.

## Documentation generation

To generate and view a local version of the documentation, use Julia v1.11 or later and run

```shell
cd docs
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. make.jl local
```

then open "docs/build/index.html" in your browser.

The pages "Tutorial" and "Implementing measures" are generated from the [Literate.jl](https://github.com/fredrikekre/Literate.jl) sources `docs/src/tutorial_lit.jl` and `docs/src/implementing_measures_lit.jl`. Their code runs when the documentation is built.

## Code reloading

When changing the code of MeasureBase.jl and testing snippets and examples in the REPL, automatic code reloading comes in very handy. Try out [Revise.jl](https://github.com/timholy/Revise.jl).
