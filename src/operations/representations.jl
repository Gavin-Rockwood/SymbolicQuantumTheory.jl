function convert_representation(x,target;expand=false)
    converted=qwalk(x) do node
        isgen(node) || return nothing
        algebra(node.atom.data.space).representation(node, target)
    end
    expand ? distribute_quantum(converted) : converted
end
to_ladder(x;expand=false)=convert_representation(x,:ladder;expand)
to_quadrature(x;expand=false)=convert_representation(x,:quadrature;expand)
