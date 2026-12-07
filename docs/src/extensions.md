# Extension API

These names are public but not exported. Extend and call them with the
`MeasureBase.` prefix.

Measures with fixed-size variates declare `MeasureBase.mspace_ndims` (and
optionally `MeasureBase.mspace_flatsize`) and implement the batched
kernels. Measures that consume a variable-sized part of a stream implement
the with-rest hooks (`MeasureBase.logdensityof_with_rest`,
`MeasureBase.transport_to_std_with_rest`,
`MeasureBase.transport_from_std_with_rest` and their `batched_` forms)
and declare `MeasureBase.fixed_stream_size`. These hooks supply densities
and point transports of whole streams. The measure can omit `basemeasure`
and supply its sampler through `MeasureBase.rand_impl`. Measures over
trees can implement their density, sampler and transports on whole trees. See
[Concepts](@ref) for both tiers, the full lists and the stream
conventions.

```@autodocs
Modules = [MeasureBase, MeasureBase.MeasureOperators]
Order = [:module, :type, :constant, :macro, :function]
Filter = t -> MeasureBaseDocs.api_section(t) == :public
```

## Testing measure implementations

```@autodocs
Modules = [MeasureBase.Interface]
Order = [:module, :function]
```
