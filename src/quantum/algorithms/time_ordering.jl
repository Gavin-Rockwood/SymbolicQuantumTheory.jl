# Visit the words in the ordered-simplex Magnus formula. Applying the
# right-nested commutator projection divides each word coefficient by its degree.
function foreach_magnus_word(consume, degree)
    word = Vector{Int}(undef, degree)
    used = falses(degree)
    function visit(position, descents)
        if position > degree
            denominator = degree^2 * binomial(degree - 1, descents)
            weight = (isodd(descents) ? -1 : 1) // denominator
            consume(word, weight)
            return
        end
        for i in 1:degree
            used[i] && continue
            word[position] = i
            used[i] = true
            visit(position + 1, descents + (position > 1 && word[position - 1] > i))
            used[i] = false
        end
    end
    visit(1, 0)
    return nothing
end

function magnus_word_work(degree)
    degree <= 3 && return 0
    return degree * factorial(big(degree))
end
