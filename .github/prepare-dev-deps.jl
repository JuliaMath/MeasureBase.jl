using Pkg

# Remove this source pin once HeterogeneousComputing 0.3 is registered.
withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
    Pkg.add(
        url = "https://github.com/oschulz/HeterogeneousComputing.jl",
        rev = "22939c0c25b1b9ebbc7b526d7fe231208c9e0156",
    )
end
