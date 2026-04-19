# Parser for the Maple-like `sys.txt` format used by Xu et al.'s
# SDD ("SubDivision Dataset", arXiv:2603.27499,
# doi:10.57760/sciencedb.34211).
#
# Format:
#
#     sys  := [ expr = 0, expr = 0, ... ];
#     vars := [ name, name, ... ];
#     ibox := [ [lo, hi], [lo, hi], ... ];
#
# Accepts both the explicit `= 0` form (non-parametric systems)
# and the bare-expression form (parametric systems).  Inequality
# constraints (`>`, `<`, `>=`, `<=`) are skipped — IRF only
# handles square equality systems.

const MAPLE_CONSTS = Dict(
    :Pi => Base.MathConstants.pi,
    :pi => Base.MathConstants.pi,
    :E  => Base.MathConstants.e,
)

# Maple → Julia function names
const MAPLE_FN_REMAP = Dict{Symbol,Symbol}(
    :ln       => :log,
    :arctan   => :atan,
    :arcsin   => :asin,
    :arccos   => :acos,
    :arctanh  => :atanh,
    :arcsinh  => :asinh,
    :arccosh  => :acosh,
)

"""
    preprocess_maple(s)

Rewrite Maple-specific numeric literal forms so Julia's `Meta.parse`
accepts them:

  * `.1e6` → `0.1e6`   (leading dot)
  * `4.` (alone), `4.*x` (before an operator) → `4.0`, `4.0*x`
    (otherwise Julia's parser interprets `.*` as broadcast)
"""
function preprocess_maple(s::AbstractString)
    s = replace(s, r"(?<![0-9A-Za-z_\.])\.([0-9])" => s"0.\1")
    s = replace(s, r"(?<=\d)\.(?=[^0-9])" => ".0")
    s = replace(s, r"(?<=\d)\.$" => ".0")
    return s
end

# ----- bracket tools -------------------------------------------------

function match_bracket(s::AbstractString, i::Int; open::Char = '[', close::Char = ']')
    depth = 0
    while i <= lastindex(s)
        c = s[i]
        c == open && (depth += 1)
        c == close && ((depth -= 1); depth == 0 && return i)
        i = nextind(s, i)
    end
    return 0
end

function top_level_split(s::AbstractString, sep::Char)
    parts = String[]
    dsq = dpa = dcu = 0
    i = firstindex(s); start = i
    while i <= lastindex(s)
        c = s[i]
        c == '[' && (dsq += 1); c == ']' && (dsq -= 1)
        c == '(' && (dpa += 1); c == ')' && (dpa -= 1)
        c == '{' && (dcu += 1); c == '}' && (dcu -= 1)
        if c == sep && dsq == dpa == dcu == 0
            push!(parts, strip(s[start:prevind(s, i)]))
            start = nextind(s, i)
        end
        i = nextind(s, i)
    end
    push!(parts, strip(s[start:end]))
    return [String(p) for p in parts if !isempty(strip(p))]
end

function extract_bracket_block(s::AbstractString, key::AbstractString)
    re = Regex("\\b$(key)\\s*:=")
    m = match(re, s)
    m === nothing && return nothing
    i = m.offset + ncodeunits(m.match)
    while i <= lastindex(s) && s[i] != '['
        i = nextind(s, i)
    end
    i > lastindex(s) && return nothing
    j = match_bracket(s, i)
    j == 0 && return nothing
    return s[nextind(s, i) : prevind(s, j)]
end

function split_equation(eq::AbstractString)
    dsq = dpa = 0
    i = firstindex(eq)
    while i <= lastindex(eq)
        c = eq[i]
        c == '[' && (dsq += 1); c == ']' && (dsq -= 1)
        c == '(' && (dpa += 1); c == ')' && (dpa -= 1)
        if c == '=' && dsq == 0 && dpa == 0
            nextc = i < lastindex(eq) ? eq[nextind(eq, i)] : ' '
            prevc = i > firstindex(eq) ? eq[prevind(eq, i)] : ' '
            (nextc == '=' || prevc == '<' || prevc == '>' ||
             prevc == '!' || prevc == '=' ||
             nextc == '<' || nextc == '>') && (i = nextind(eq, i); continue)
            return strip(eq[1:prevind(eq, i)]), strip(eq[nextind(eq, i):end])
        end
        i = nextind(eq, i)
    end
    return nothing, nothing
end

# ----- numeric parsing ----------------------------------------------

function parse_maple_num(s::AbstractString)
    s = strip(s); isempty(s) && return nothing
    try
        ex = Meta.parse(s)
        ex isa Number && return Float64(ex)
        ex isa Symbol && haskey(MAPLE_CONSTS, ex) && return Float64(MAPLE_CONSTS[ex])
        ex isa Expr && ex.head == :call && begin
            val = eval_maple(ex)
            val isa Number && return Float64(val)
        end
    catch
    end
    return nothing
end

function eval_maple(ex)
    ex isa Number && return ex
    ex isa Symbol && return get(MAPLE_CONSTS, ex,
                                ex === :infinity || ex === :Infinity || ex === :inf ? Inf : nothing)
    ex isa Expr && ex.head == :call || return nothing
    fn = ex.args[1]
    args = [eval_maple(a) for a in ex.args[2:end]]
    any(a -> a === nothing, args) && return nothing
    fn === :+ && return sum(args)
    fn === :- && return length(args) == 1 ? -args[1] : args[1] - args[2]
    fn === :* && return prod(args)
    fn === :/ && return args[1] / args[2]
    fn === :^ && return args[1] ^ args[2]
    fn === :sqrt && return sqrt(args[1])
    fn === :exp  && return exp(args[1])
    fn === :log  && return log(args[1])
    fn === :sin  && return sin(args[1])
    fn === :cos  && return cos(args[1])
    fn === :tan  && return tan(args[1])
    return nothing
end

# ----- expression rewriter -------------------------------------------

function rewrite_vars(expr, name_idx::Dict{String,Int})
    expr isa Number && return expr
    if expr isa Symbol
        nm = String(expr)
        haskey(name_idx, nm) && return :(x[$(name_idx[nm])])
        haskey(MAPLE_CONSTS, expr) && return Float64(MAPLE_CONSTS[expr])
        return expr
    end
    expr isa Expr || return expr
    if expr.head === :call
        fn = expr.args[1]
        fn isa Symbol && haskey(MAPLE_FN_REMAP, fn) && (fn = MAPLE_FN_REMAP[fn])
        return Expr(:call, fn, (rewrite_vars(a, name_idx) for a in expr.args[2:end])...)
    end
    return Expr(expr.head, (rewrite_vars(a, name_idx) for a in expr.args)...)
end

# ----- public API ---------------------------------------------------

"""
    parse_sdd_sys(path) -> NamedTuple or nothing

Parse an SDD `sys.txt` file.  Returns
`(f, X0, varnames, nvars, nconstr, path)` on success, `nothing`
on parse failure or non-square systems.

`f` is a `RuntimeGeneratedFunction` so it dispatches at the current
world age (no `invokelatest` needed).
"""
function parse_sdd_sys(path::AbstractString)
    raw = read(path, String)
    src = preprocess_maple(raw)

    sys_block  = extract_bracket_block(src, "sys")
    vars_block = extract_bracket_block(src, "vars")
    ibox_block = extract_bracket_block(src, "ibox")
    (sys_block === nothing || vars_block === nothing || ibox_block === nothing) &&
        return nothing

    varnames = [String(strip(s)) for s in top_level_split(vars_block, ',')]
    filter!(!isempty, varnames)
    nvars = length(varnames)
    nvars == 0 && return nothing
    name_idx = Dict{String,Int}(varnames[i] => i for i in 1:nvars)

    bx_parts = top_level_split(ibox_block, ',')
    X0 = Interval{Float64}[]
    for part in bx_parts
        m = match(r"^\s*\[\s*(.+?)\s*,\s*(.+?)\s*\]\s*$", part)
        m === nothing && return nothing
        lo = parse_maple_num(m.captures[1])
        hi = parse_maple_num(m.captures[2])
        (lo === nothing || hi === nothing) && return nothing
        push!(X0, interval(lo, hi))
    end
    length(X0) == nvars || return nothing

    eq_parts = top_level_split(sys_block, ',')
    isempty(eq_parts) && return nothing
    body_exprs = Expr[]
    for eq in eq_parts
        # Skip inequality constraints.
        if occursin("<=", eq) || occursin(">=", eq) ||
           occursin(r"(^|[^<>=!])>[^=]", eq) || occursin(r"(^|[^<>=!])<[^=]", eq)
            continue
        end
        lhs, rhs = split_equation(eq)
        if lhs === nothing
            lhs, rhs = eq, "0"
        end
        expr_src = "($(lhs)) - ($(rhs))"
        parsed = try Meta.parse(expr_src) catch; return nothing end
        parsed === nothing && return nothing
        push!(body_exprs, rewrite_vars(parsed, name_idx))
    end
    nconstr = length(body_exprs)
    nconstr == nvars || return nothing

    body = Expr(:vect, body_exprs...)
    fx = :(x -> $body)
    f = try
        @RuntimeGeneratedFunction(fx)
    catch
        return nothing
    end

    return (f = f, X0 = X0, varnames = varnames,
            nvars = nvars, nconstr = nconstr, path = String(path))
end

"""
    parse_solutions(path) -> Vector{Vector{Interval{Float64}}}

Parse `certifiedSols := [...]` from an SDD `solution.txt`.  Returns
a vector of n-dimensional boxes (one per certified root).
"""
function parse_solutions(path::AbstractString)
    isfile(path) || return Vector{Vector{Interval{Float64}}}()
    raw = read(path, String)
    m = match(r"certifiedSols\s*:=", raw)
    m === nothing && return Vector{Vector{Interval{Float64}}}()
    i = m.offset + ncodeunits(m.match)
    while i <= lastindex(raw) && raw[i] != '['
        i = nextind(raw, i)
    end
    i > lastindex(raw) && return Vector{Vector{Interval{Float64}}}()
    j = match_bracket(raw, i)
    j == 0 && return Vector{Vector{Interval{Float64}}}()
    inner = raw[nextind(raw, i) : prevind(raw, j)]

    solutions = Vector{Vector{Interval{Float64}}}()
    k = firstindex(inner)
    while k <= lastindex(inner)
        c = inner[k]
        if c == '['
            kend = match_bracket(inner, k)
            kend == 0 && break
            block = inner[nextind(inner, k) : prevind(inner, kend)]
            parts = top_level_split(block, ',')
            intervals = Tuple{String, Interval{Float64}}[]
            ok = true
            for p in parts
                mm = match(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*\[\s*(.+?)\s*,\s*(.+?)\s*\]\s*$", p)
                mm === nothing && (ok = false; break)
                lo = parse_maple_num(mm.captures[2])
                hi = parse_maple_num(mm.captures[3])
                (lo === nothing || hi === nothing) && (ok = false; break)
                push!(intervals, (String(mm.captures[1]), interval(lo, hi)))
            end
            ok && !isempty(intervals) && push!(solutions, [ii[2] for ii in intervals])
            k = nextind(inner, kend)
        else
            k = nextind(inner, k)
        end
    end
    return solutions
end

"""
    BenchmarkInstance

An SDD instance ready to benchmark: parsed system `f`, search box
`X0`, expected ground-truth root boxes, and the instance's
human-readable name and path.
"""
struct BenchmarkInstance
    f
    X0::Vector{Interval{Float64}}
    name::String
    varnames::Vector{String}
    gt_roots::Vector{Vector{Interval{Float64}}}
    path::String
end

"""
    load_sdd_instance(instance_dir) -> BenchmarkInstance or nothing

Load an SDD instance folder (containing `sys.txt`, `solution.txt`,
optionally `info.txt`).
"""
function load_sdd_instance(instance_dir::AbstractString)
    sys_path = joinpath(instance_dir, "sys.txt")
    isfile(sys_path) || return nothing
    inst = parse_sdd_sys(sys_path)
    inst === nothing && return nothing
    gt = parse_solutions(joinpath(instance_dir, "solution.txt"))
    info = joinpath(instance_dir, "info.txt")
    name = basename(instance_dir)
    if isfile(info)
        m = match(r"sysname\s*:=\s*\"([^\"]+)\"", read(info, String))
        m !== nothing && (name = m.captures[1])
    end
    return BenchmarkInstance(inst.f, inst.X0, name, inst.varnames, gt, inst.path)
end
