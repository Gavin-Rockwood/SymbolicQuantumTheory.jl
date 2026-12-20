# Display metadata leaves the UUID-bearing scalar identity intact.
struct IndexDisplayName end

struct Index
    id::UUID
    name::Symbol
    measure::AbstractMeasure
    symbol::Any
end
function Index(name::Symbol,measure::AbstractMeasure)
    id=uuid4()
    variable=Symbolics.variable(Symbol(name,"_",replace(string(id),"-"=>"")))
    variable = Symbolics.wrap(SymbolicUtils.setmetadata(Symbolics.unwrap(variable), IndexDisplayName, name))
    Index(id,name,measure,variable)
end
indexvalue(i::Index)=i.symbol
Base.isequal(a::Index,b::Index)=isequal(a.id,b.id)
Base.:(==)(a::Index,b::Index)=isequal(a,b)
Base.hash(a::Index,h::UInt)=hash(a.id,h)
Base.show(io::IO,i::Index)=print(io,i.name,"#",string(i.id)[1:6])
