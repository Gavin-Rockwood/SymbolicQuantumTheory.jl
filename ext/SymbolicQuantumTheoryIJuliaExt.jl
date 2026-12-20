module SymbolicQuantumTheoryIJuliaExt

import IJulia
import SymbolicQuantumTheory

function __init__()
    mime = MIME"text/vnd.mermaid"()
    registered = any(IJulia.ijulia_mime_types) do entry
        entry isa AbstractVector ? mime in entry : entry == mime
    end
    registered || IJulia.register_mime(mime)
end

end
