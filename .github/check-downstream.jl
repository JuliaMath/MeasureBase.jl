using Pkg

Pkg.develop(path = dirname(@__DIR__))
Pkg.instantiate()
Pkg.build()
Pkg.test()
