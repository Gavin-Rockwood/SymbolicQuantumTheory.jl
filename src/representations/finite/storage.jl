# Copy mutable input matrices into immutable data. Each evaluation returns fresh storage.
struct FrozenMatrix
    data::Tuple
    rows::Int
    columns::Int
end
FrozenMatrix(m::AbstractMatrix)=FrozenMatrix(Tuple(vec(copy(m))),size(m,1),size(m,2))
materialize(m::FrozenMatrix)=reshape(collect(m.data),m.rows,m.columns)
