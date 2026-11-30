using Pkg

# Remove this source pin once HeterogeneousComputing 0.3 is registered.
withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
    Pkg.add(
        url = "https://github.com/oschulz/HeterogeneousComputing.jl",
        rev = "a6095166801f916cd227a45428f5e52b84729905",
    )
end
