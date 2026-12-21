using Pkg

# Remove this source pin once HeterogeneousComputing 0.3 is registered.
withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
    Pkg.add(
        url = "https://github.com/oschulz/HeterogeneousComputing.jl",
        rev = "266d6d141e2a1d21e3bc568170edf0e1276e5e31",
    )
end
