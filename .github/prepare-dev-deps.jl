using Pkg

# Remove this source pin once HeterogeneousComputing 0.3 is registered.
withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
    Pkg.add(
        url = "https://github.com/oschulz/HeterogeneousComputing.jl",
        rev = "213856785d22ad8fadb6ef631f0476f045684ef8",
    )
end
