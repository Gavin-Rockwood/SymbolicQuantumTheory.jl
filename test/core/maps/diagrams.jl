@testset "Map diagrams preserve the written path and evaluated points" begin
    X, Y = Space(:diagram_X), Space(:diagram_Y)
    loop = Map(:loop, X, X)
    f = Map(:f, X, Y)
    id = identitymap(X)
    composite = f ∘ loop ∘ id ∘ loop
    path = diagram(composite)
    @test path.paths == ((loop, id, loop, f),)
    @test isempty(path.points)
    @test path.status === :none
    @test diagram(f).paths == ((f,),)

    x = Point(X, :x)
    through = diagram(f ∘ loop, x)
    @test through.paths == ((loop, f),)
    @test through.points == (x, loop(x), f(loop(x)))
    @test occursin(raw"\mapsto", repr(MIME"text/latex"(), through))
    pending = Point(Space(:elsewhere), :pending)
    @test diagram(f, pending).points == (pending, f(pending))
    denied = Relations(; assumptions=(Assumption(pending, Not(Membership(X))),))
    @test_throws ArgumentError diagram(f, pending; relations=denied)

    inc = concrete_map(x -> x + 1, X, X)
    square = concrete_map(abs2, X, X)
    two = concrete_point(X, 2)
    concrete = diagram(square ∘ inc, two)
    @test concrete.points == (two, concrete_point(X, 3), concrete_point(X, 9))
end

@testset "Parallel map diagrams track scoped equality and intrinsic squares" begin
    X, Y, Z, W = (Space(name) for name in (:diagram_X, :diagram_Y, :diagram_Z, :diagram_W))
    f, g = Map(:f, X, Y), Map(:g, Y, W)
    h, k = Map(:h, X, Z), Map(:k, Z, W)
    left, right = g ∘ f, k ∘ h
    claim = Equation(left, right)
    R = Relations(; equations=(claim,))
    denied = Relations(; assumptions=(Assumption(left, Not(EqualTo(right))),))
    open = diagram(left, right)
    @test open.paths == ((f, g), (h, k))
    @test isempty(open.points)
    @test open.status === :open
    @test diagram(claim).status === :assumed
    @test diagram(left, left).status === :derived
    @test diagram(left, right; relations=R).status === :assumed
    @test diagram(claim; relations=R).status === :assumed
    @test diagram(left, right; relations=denied).status === :contradicted
    @test diagram(left, right).status === :open
    @test occursin(raw"\downarrow", repr(MIME"text/latex"(), open))
    @test occursin(raw"\overset{?}{=}", repr(MIME"text/latex"(), open))
    @test occursin(raw"\text{assumed}", repr(MIME"text/latex"(), diagram(claim)))
    @test_throws DimensionMismatch diagram(f, h)

    P = pullback(g, k)
    square = diagram(P)
    @test square.paths == ((projection(P, 2), k), (projection(P, 1), g))
    @test square.status === :derived
    @test isempty(square.points)
    @test diagram(g ∘ projection(P, 1), k ∘ projection(P, 2)).status === :derived
end

@testset "Map and quantum diagram rendering" begin
    X, Y = Space(Symbol("input_%")), Space(Symbol("output#"))
    f = Map(Symbol("send_%"), X, Y)
    plain = repr(f)
    rendered = repr(MIME"text/latex"(), diagram(f))
    @test occursin(raw"\begin{array}", rendered)
    @test occursin(raw"\xrightarrow", rendered)
    @test occursin(raw"\_", rendered)
    @test occursin(raw"\%", rendered)
    @test occursin(raw"\#", rendered)
    @test repr(f) == plain
    signature = repr(MIME"text/latex"(), f)
    @test startswith(signature, raw"$$") && endswith(signature, raw"$$")
    @test occursin(raw"\colon", signature)
    @test occursin(raw"\longrightarrow", signature)
    @test !occursin(raw"\begin{array}", signature)
    @test !occursin(raw"\xrightarrow", signature)

    U, V, W = Space(:signature_X), Space(:signature_Y), Space(:signature_Z)
    first_map, next_map = Map(:sig_f, U, V), Map(:sig_g, V, W)
    composite = next_map ∘ first_map
    composite_signature = repr(MIME"text/latex"(), composite)
    @test occursin(r"sig.*g.*\\circ.*sig.*f", composite_signature)
    @test occursin("signature", composite_signature)
    @test !occursin("signature\\_Y", composite_signature)
    @test occursin("signature\\_Y", repr(MIME"text/latex"(), diagram(composite)))

    H1, H2 = HilbertSpace(:diagram_left), HilbertSpace(:diagram_right)
    expr = operator(:A, H1) * operator(:B, H2)
    qdiagram = diagram(expr)
    @test qdiagram.paths == ((generate_map(expr),),)
    @test qdiagram.status === :none
    latex = repr(MIME"text/latex"(), qdiagram)
    @test occursin("diagram", latex)
    @test occursin("left", latex) && occursin("right", latex)
    @test occursin(raw"\lvert", repr(MIME"text/latex"(), ket(:state, H1)))
end

@testset "Diagram details show selected structure and established properties" begin
    @algebra DiagramCharge begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    q = DiagramCharge(:q1)
    latex(d) = repr(MIME"text/latex"(), d)
    compact = latex(diagram(q.N))
    typed = latex(diagram(q.N; depth=1))
    expanded = latex(diagram(q.N; depth=2))
    full = latex(diagram(q.N; depth=:full))
    @test occursin(raw"\mathcal{H}", compact) && occursin("q1", compact)
    @test !occursin("Hom", compact) && !occursin("End", compact)
    @test occursin(r"Hom|End", typed)
    @test typed != expanded
    @test expanded != full
    @test full == latex(diagram(q.N; structure=true))
    @test typed == latex(diagram(q.N; structure=true, depth=1))
    @test occursin(r"(?i)unitary", latex(diagram(q.S; properties=true)))
    @test !occursin(r"(?i)unitary", latex(diagram(q.N; properties=true)))
    @test !occursin(r"(?i)unitary", latex(diagram(q.S)))
    N = generate_map(q.N)
    unitary_scope = Relations(; assumptions=(Assumption(N, Unitary()),))
    @test occursin(r"(?i)unitary", latex(diagram(N; properties=true, relations=unitary_scope)))
    @test !occursin(r"(?i)unitary", latex(diagram(N; properties=true)))
    @test_throws ArgumentError diagram(q.N; depth=-1)
    @test_throws ArgumentError diagram(q.N; depth=:invalid)
    @test_throws ArgumentError diagram(q.N; backend=:invalid)

    H = q.space
    operation = inner_product(H)
    detailed = latex(diagram(operation; depth=:full))
    @test (:operation, :inner, (H, H), ComplexField()) in diagram(operation; depth=:full).details
    @test occursin(raw"\mathbb{C}", detailed)
    @test latex(diagram(operation; depth=0)) != detailed

    X, Y, Z = Space(:detail_X), Space(:detail_Y), Space(:detail_Z)
    f, x = Map(:detail_f, X, Y), Point(Z, :input)
    trace = diagram(f, x; depth=:full, properties=true, backend=:tikz)
    @test trace.points == (x, f(x))
    @test Assumption(x, Membership(X)) in domain_conditions(last(trace.points))
    R = Relations(; assumptions=(Assumption(x, Not(Membership(X))),))
    @test_throws ArgumentError diagram(f, x; depth=:full, properties=true, backend=:tikz, relations=R)
end

@testset "TikZ diagrams share paths, points, and equality status" begin
    X, Y, Z = Space(Symbol("input_%")), Space(Symbol("middle_#%")), Space(:target)
    f, g = Map(Symbol("send_%"), X, Y), Map(:g, Y, Z)
    P = pullback(g, g)
    d = diagram(P; backend=:tikz)
    @test d.paths == diagram(P).paths
    @test d.status === :derived
    source = tikz(d)
    @test occursin(raw"\begin{tikzcd}", source)
    @test occursin(raw"\arrow[r,", source) && occursin(raw"\arrow[d,", source)
    @test occursin(raw"\%", source) && occursin(raw"\#", source) && occursin(raw"\_", source)
    @test occursin("derived", source)

    x = Point(X, :x)
    trace = diagram(g ∘ f, x; backend=:tikz)
    @test trace.points == diagram(g ∘ f, x).points
    @test occursin(raw"\arrow[r, mapsto]", tikz(trace))

    other = Map(:other, X, Z)
    comparison = Equation(g ∘ f, other)
    open = diagram(g ∘ f, other; backend=:tikz)
    assumed = diagram(comparison; backend=:tikz)
    denied = Relations(; assumptions=(Assumption(g ∘ f, Not(EqualTo(other))),))
    @test open.status === :open
    @test assumed.status === :assumed
    @test diagram(g ∘ f, other; backend=:tikz, relations=denied).status === :contradicted
    @test occursin("open", tikz(open))
    @test occursin("assumed", tikz(assumed))
    @test occursin("contradicted", tikz(diagram(g ∘ f, other; backend=:tikz, relations=denied)))

    svg = MIME"image/svg+xml"()
    @test !showable(svg, diagram(P))
    withenv("PATH" => "") do
        @test !showable(svg, d)
        @test tikz(d) == source
    end
    if showable(svg, d)
        @test occursin("<svg", repr(svg, d))
    end
end

@testset "Diagram laws report commutative linearity squares" begin
    F = RealField()
    V, W = VectorSpace(:law_V, F), VectorSpace(:law_W, F)
    A = Map(:A, Hom(V, W))
    additive = diagram(A; law=:addition)
    scaling = diagram(A; law=:scalar_multiplication, backend=:tikz)
    @test additive.status === scaling.status === :derived
    @test Set(additive.paths) ==
          Set(((addition(V), A), (A × A, addition(W))))
    @test Set(scaling.paths) ==
          Set(((scalar_multiplication(V), A), (identitymap(F) × A, scalar_multiplication(W))))
    @test occursin(raw"\arrow[d,", tikz(scaling))
    @test occursin("derived", tikz(scaling))
    @test occursin(raw"\xrightarrow{\mathrm{A}\times \mathrm{A}}",
                   repr(MIME"text/latex"(), additive))
    plain = Map(:unproved, V, W)
    @test_throws ArgumentError diagram(plain; law=:addition)
    local_proof = Relations(; assumptions=(Assumption(plain, Linear(F)),))
    @test diagram(plain; law=:addition, field=F, relations=local_proof).status === :assumed
    @test_throws ArgumentError diagram(plain; law=:addition)
    @test_throws ArgumentError diagram(A; law=:unsupported)
end

@testset "Structure diagrams traverse actual objects and share endpoint nodes" begin
    @algebra StructureCharge begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    q1, q2 = StructureCharge(:structure_q1), StructureCharge(:structure_q2)
    N = generate_map(q1.N)
    plain(x) = repr(MIME"text/plain"(), x)
    root = structure_diagram(N; depth=0)
    immediate = structure_diagram(N; depth=1)
    standard = structure_diagram(N)
    full = structure_diagram(N; depth=:full)
    @test root.root == 1
    @test length(root.nodes) == 1 && isempty(root.edges)
    @test length(immediate.nodes) > 1
    @test length(immediate.nodes) <= length(standard.nodes) <= length(full.nodes)
    @test length(immediate.nodes) < length(full.nodes)
    generated = structure_diagram(q1.N; depth=:full)
    @test map(node -> (node.title, node.details), generated.nodes) ==
          map(node -> (node.title, node.details), full.nodes)
    @test map(edge -> (edge.from, edge.to, edge.label), generated.edges) ==
          map(edge -> (edge.from, edge.to, edge.label), full.edges)
    @test any(edge -> edge.from == full.root && occursin("domain", edge.label) &&
                      occursin("codomain", edge.label), full.edges)
    @test occursin("End", plain(immediate))
    @test occursin("ℋ[structure_q1]", plain(N))
    @test !occursin("Space(", plain(N))
    @test occursin("structure_q1", plain(full))
    @test occursin("ℂ", plain(full))
    @test any(node -> occursin(r"(?i)inner product", node.title), standard.nodes)
    @test any(node -> node.title == "Vector operations", full.nodes)
    @test occursin(r"(?i)inner product|⟨", plain(full))
    @test occursin(r"(?i)complete", plain(full))
    @test occursin("×", plain(full))
    @test !occursin("InnerProductStructure(", plain(full))

    point = structure_diagram(ket_vector(q1.charge(2)); depth=1)
    @test length(point.nodes) >= 2
    @test occursin("|2⟩[charge]", point.nodes[point.root].title)
    @test any(edge -> edge.from == point.root && occursin(r"(?i)member|space", edge.label), point.edges)
    @test structure_diagram(q1.space; depth=0).nodes[1].title != point.nodes[point.root].title

    joint_map = generate_map(q1.N * q2.N)
    joint = structure_diagram(joint_map; depth=:full)
    detail = plain(joint)
    @test occursin("structure_q1", detail) && occursin("structure_q2", detail)
    @test occursin(r"(?i)algebraic tensor", detail)
    @test !occursin("Hilbert tensor", detail)
    @test length(joint.nodes) < 40
    keyed = structure_diagram(indexed_tensor(:left_key => q1.space, :right_key => q1.space); depth=1)
    @test length(keyed.nodes) == 2
    @test Set(edge.label for edge in keyed.edges) == Set(("factor left_key", "factor right_key"))
    @test all(edge -> edge.from == keyed.root && edge.to == 2, keyed.edges)

    X, Y, Z = (Space(name) for name in (:graph_X, :graph_Y, :graph_Z))
    f, g, loop = Map(:graph_f, X, Y), Map(:graph_g, Y, Z), Map(:graph_loop, X, X)
    composite = g ∘ f ∘ loop ∘ loop
    graph = structure_diagram(composite; depth=:full)
    title(fragment) = findall(node -> occursin(fragment, node.title), graph.nodes)
    intermediate = title("graph_Y")
    repeated = findall(node -> node.title == "graph_loop", graph.nodes)
    @test length(intermediate) == 1
    @test length(repeated) == 1
    positions = [edge.label for edge in graph.edges if edge.from == graph.root && edge.to in repeated]
    @test positions == ["factor 1", "factor 2"]
    factor_order = [graph.nodes[edge.to].title for edge in graph.edges
                    if edge.from == graph.root && startswith(edge.label, "factor ")]
    @test factor_order == ["graph_loop", "graph_loop", "graph_f", "graph_g"]
    @test occursin("graph_f", plain(graph)) && occursin("graph_g", plain(graph))

    P = pullback(g, Map(:graph_k, X, Z))
    pullback_view = plain(structure_diagram(P; depth=:full))
    @test occursin("graph_g", pullback_view) && occursin("graph_k", pullback_view)
end

@testset "Basis labels remain visible after map generation and evaluation" begin
    @algebra DiagramBases begin
        @basis z(n ∈ 0:1) begin end
        @basis x(n ∈ 0:1) begin end
    end
    q1, q2 = DiagramBases(:q_1), DiagramBases(:q_2)
    ket_map = generate_map(q1.z(0))
    bra_map = generate_map(q1.z(0)')
    joint_map = generate_map(q1.z(0) * q2.x(1))
    evaluated = ket_vector(q1.z(0))
    latex(value) = repr(MIME"text/latex"(), value)
    plain(value) = repr(MIME"text/plain"(), value)

    @test repr(ket_map) == "z(0)"
    @test occursin("z(0)", repr(evaluated))
    @test occursin("|0⟩[z]", plain(ket_map))
    @test occursin("⟨0|[z]", plain(bra_map))
    @test occursin(raw"\lvert{0}\rangle_{\mathrm{z}}", latex(ket_map))
    @test occursin(raw"\langle{0}\rvert_{\mathrm{z}}", latex(bra_map))
    @test occursin("|0⟩[z,q_1] ⊗ |1⟩[x,q_2]", plain(joint_map))
    @test occursin(raw"\lvert{0}\rangle_{\mathrm{z},\mathrm{q\_1}}", latex(joint_map))
    @test occursin(raw"\lvert{1}\rangle_{\mathrm{x},\mathrm{q\_2}}", latex(joint_map))
    source = tikz(diagram(joint_map; backend=:tikz))
    @test occursin(raw"\lvert{0}\rangle_{\mathrm{z},\mathrm{q\_1}}", source)
    trace = diagram(identitymap(q1.space), evaluated)
    @test occursin("|0⟩[z] ↦ |0⟩[z]", plain(trace))
    @test occursin(raw"\mapsto & \lvert{0}\rangle_{\mathrm{z}}", latex(trace))
    @test !occursin("BasisKetLabel", plain(evaluated))
end

@testset "Structure views preserve scope, guards, and backend-specific MIME" begin
    X, Y, Z = Space(:scope_X), Space(:scope_Y), Space(:scope_Z)
    f, x = Map(:scope_f, X, Y), Point(Z, :scope_x)
    applied = f(x)
    outline(value; options...) = repr(MIME"text/plain"(), structure_diagram(value; backend=:outline, options...))
    pending = outline(applied; depth=0)
    @test occursin(r"(?i)requires", pending)
    local_membership = Relations(; assumptions=(Assumption(x, Membership(X)),))
    @test !occursin(r"(?i)requires", outline(applied; depth=0, relations=local_membership))
    denied = Relations(; assumptions=(Assumption(x, Not(Membership(X))),))
    @test occursin(r"(?i)contradicted", outline(applied; depth=0, relations=denied))
    @test outline(applied; depth=0) == pending

    local_injective = Relations(; assumptions=(Assumption(f, Injective()),))
    @test occursin(r"(?i)injective", outline(f; properties=true, relations=local_injective))
    @test !occursin(r"(?i)injective", outline(f; properties=true))
    @test !occursin(r"(?i)injective", outline(f; relations=local_injective))

    H = HilbertSpace(:structure_ambient)
    D = dense_domain(H, VectorSpace(:structure_restricted, ComplexField()))
    A = Map(:structure_operator, Hom(D, H))
    restricted = outline(A; depth=:full)
    @test occursin("structure_restricted", restricted) && occursin("structure_ambient", restricted)
    @test occursin(r"(?i)restrict|ambient", restricted)
    @test occursin(raw"\mathcal{D}", repr(MIME"text/latex"(), A))

    injection = "quoted \"<label>[x]\""
    view = structure_diagram(Space(Symbol(injection)))
    fallback = structure_diagram(Space(Symbol(injection)); backend=:outline)
    mmd = MIME"text/vnd.mermaid"()
    @test showable(mmd, view)
    @test !showable(mmd, fallback)
    @test showable(MIME"text/plain"(), view)
    @test showable(MIME"text/plain"(), fallback)
    source = mermaid(view)
    @test repr(mmd, view) == source == mermaid(fallback)
    @test occursin("flowchart", source) && occursin("n1", source)
    @test occursin("#34;", source) && occursin("#60;", source) && occursin("#91;", source)
    @test !occursin("<label>", source)
    @test !occursin("```", source)
    @test_throws ArgumentError structure_diagram(X; depth=-1)
    @test_throws ArgumentError structure_diagram(X; depth=:invalid)
    @test_throws ArgumentError structure_diagram(X; backend=:tikz)
end

@testset "Compact diagrams of joint map arithmetic" begin
    H, K = HilbertSpace(:joint_q1), HilbertSpace(:joint_q2)
    N, M = operator(:N, H), operator(:M, K)
    sum = generate_map(N + 2M)
    plain = repr(MIME"text/plain"(), sum)
    latex = repr(MIME"text/latex"(), sum)
    @test occursin("N[joint_q1]", plain) && occursin("M[joint_q2]", plain)
    @test occursin("id(ℋ[joint_q1])", plain) && occursin("id(ℋ[joint_q2])", plain)
    @test !occursin("InnerProductStructure", plain) && !occursin("=>", plain)
    @test occursin(raw"{\hat{\mathrm{N}}}_{\mathrm{joint\_q1}}", latex)
    @test occursin(raw"\mathrm{id}_{\mathcal{H}_{\mathrm{joint\_q2}}}", latex)
    @test !occursin(raw"\mathrm{joint\_q2}}}}_{", latex)

    view = structure_diagram(sum)
    @test first(view.nodes).title == "Sum of maps"
    @test startswith(only(first(view.nodes).details), "Sum ∈ End")
    @test [edge.label for edge in view.edges if edge.from == view.root] ==
          ["domain and codomain", "summand 1", "summand 2"]
    @test !occursin("InnerProductStructure", mermaid(view))

    identity = identitymap(H)
    keyed = indexed_tensor(:other => identity, K => generate_map(M))
    @test occursin("id(ℋ[joint_q1])[other]", repr(MIME"text/plain"(), keyed))
    @test occursin(raw"_{\mathrm{other}}", repr(MIME"text/latex"(), keyed))
end
