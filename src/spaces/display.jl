Base.show(io::IO,h::ContinuousSpace) = print(io,h.name)
Base.show(io::IO,h::HilbertSpace) = print(io,h.name)
Base.show(io::IO,h::AbstractSpace) = print(io, nameof(typeof(h)), "(", spacekey(h), ")")
