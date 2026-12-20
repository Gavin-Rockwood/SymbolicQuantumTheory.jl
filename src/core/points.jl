"""A symbolic point with a distinguished space and explicit declarations."""
struct Point
    method::Function
    arguments::Tuple
    space::AbstractSpace
    properties::Tuple{Vararg{Property}}

    function Point(method::Function, arguments::Tuple, space::AbstractSpace,
                   properties::Tuple{Vararg{Property}})
        is_function_space(space) &&
            throw(ArgumentError("use Map to declare a member of a function space"))
        for property in properties
            target = membership_target(property)
            if target !== nothing && is_function_space(target)
                throw(ArgumentError("use Map to declare membership in a function space"))
            end
        end
        check_defining_data(method)
        check_defining_data(arguments)
        check_defining_data(space)
        return new(method, arguments, space, unique_declarations(properties))
    end
end

Point(space::AbstractSpace, name::Symbol; properties=()) =
    Point(identity, (name,), space, properties)

check_defining_data(::Point) = nothing

point_identity_arguments(method, arguments) = arguments

point_identity(point::Point) =
    (point.method, point_identity_arguments(point.method, point.arguments),
     point.space, declaration_identity(point.properties))

Base.isequal(left::Point, right::Point) =
    left === right || isequal(point_identity(left), point_identity(right))
Base.:(==)(left::Point, right::Point) = isequal(left, right)
Base.hash(point::Point, seed::UInt) = hash(point_identity(point), hash(Point, seed))

function show_value(io::IO, value)
    if value.method === identity
        print(io, only(value.arguments))
    elseif value.method === evaluate
        map, argument = value.arguments
        show(io, map)
        print(io, '(')
        show(io, argument)
        print(io, ')')
    else
        show_constructed(io, value.method, value)
    end
end

function show_constructed(io::IO, method, value)
    print(io, method)
    show(io, value.arguments)
end

Base.show(io::IO, point::Point) = show_value(io, point)

function Base.show(io::IO, ::MIME"text/plain", point::Point)
    show(io, point)
    print(io, " ∈ ")
    show(io, point.space)
end
