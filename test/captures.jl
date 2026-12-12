using JosephsonCircuits
using Test

# The variables which closures capture boxed in the methods the modules
# `owners` define, methods of other modules' functions included, from
# their lowered code, and the number of methods read: the methods of the
# functions and types `modules` name. A variable which a closure captures
# and which is assigned more than once, or a variable of the enclosing
# function which a closure assigns, is held in a box: each use of it is a
# dynamic call on a value of unknown type, and a closure meant to have a
# local of its own writes the enclosing function's.
function boxedcaptures(owners, modules)
    seen = Base.IdSet{Method}()
    boxed = String[]
    for mod in modules, n in names(mod; all = true)
        # reading a deprecated name warns, and what it names has another
        (isdefined(mod, n) && !Base.isdeprecated(mod, n)) || continue
        f = getglobal(mod, n)
        (f isa Function || f isa Type) || continue
        ms = try
            methods(f)
        catch
            continue
        end
        for m in ms
            (m.module in owners && !(m in seen)) || continue
            # a generated function's body is made for each signature, and
            # has no lowered code of its own to read
            isdefined(m, :generator) && !isdefined(m, :source) && continue
            push!(seen, m)
            ci = Base.uncompressed_ast(m)
            vars = [ci.slotnames[st.args[1].id] for st in ci.code if st isa Expr &&
                st.head === :(=) && st.args[1] isa Core.SlotNumber && occursin("Core.Box", string(st.args[2]))]
            isempty(vars) || push!(boxed, "$(m.file):$(m.line) $(m.name): $(join(vars, ", "))")
        end
    end
    return boxed, length(seen)
end

# the module `m` and the modules defined within it, into `owners`
function addsubmodules!(owners, m::Module)
    push!(owners, m)
    for n in names(m; all = true)
        isdefined(m, n) || continue
        s = getglobal(m, n)
        s isa Module && s !== m && parentmodule(s) === m && !(s in owners) &&
            addsubmodules!(owners, s)
    end
    return owners
end

# the control of the scan: a closure which assigns a variable of its
# enclosing function, which is boxed, and the same sum in a loop, which is
# not
module BoxedCaptureControl
function boxedsum(xs)
    total = 0
    foreach(x -> (total += x), xs)
    return total
end
function loopsum(xs)
    total = 0
    for x in xs
        total += x
    end
    return total
end
end

@testset "closures capture no variable boxed" begin
    # the scan finds the box of the control, and only that, on this
    # Julia's lowering
    boxed, scanned = boxedcaptures(Set([BoxedCaptureControl]),
        [BoxedCaptureControl])
    @test scanned >= 2
    @test length(boxed) == 1 && endswith(only(boxed), " boxedsum: total")
    # the methods the package, its submodules and its loaded extensions
    # define
    owners = Set{Module}()
    for m in Base.loaded_modules_array()
        startswith(string(nameof(m)), "JosephsonCircuits") &&
            addsubmodules!(owners, m)
    end
    boxed, scanned = boxedcaptures(owners,
        union(Base.loaded_modules_array(), owners))
    # the submodules are among them
    @test JosephsonCircuits.StructuredLU in owners
    # the scan read the package's methods
    @test scanned > 1000
    @test boxed == String[]
end
