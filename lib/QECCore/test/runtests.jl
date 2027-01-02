using ParallelTestRunner
using Pkg

const WORKER_FLAGS = ["--threads=$(Threads.nthreads())"]

const TEST_PROJECTS = Dict(
    "oscar" => normpath(joinpath(@__DIR__, "projects", "oscar")),
    "jet" => normpath(joinpath(@__DIR__, "projects", "jet")),
)

# Use the root Oscar project when testing against the local QuantumClifford checkout.
const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
if Base.find_package("QuantumClifford") == joinpath(REPO_ROOT, "src", "QuantumClifford.jl")
    TEST_PROJECTS["oscar"] = joinpath(REPO_ROOT, "test", "projects", "oscar")
end

const OSCAR_PREFIXES = ("general/oscar/", "general/codes/oscar/")
const OSCAR_ONLY_TESTS = (
    "general/codes/oscar/generalized_circulant_bivariate_bicycle_tests",
)

const DOWNGRADE_TEST = get(ENV, "QUANTUMSAVORY_DOWNGRADE_TEST", "") == "true"
const OSCAR_SUPPORTED =
    !DOWNGRADE_TEST &&
    !Sys.iswindows() &&
    Sys.ARCH == :x86_64 &&
    VERSION >= v"1.11"

args = parse_args(isempty(ARGS) ? ["general"] : ARGS)
isempty(args.positionals) && push!(args.positionals, "general")
jet_only =
    isnothing(args.list) &&
    length(args.positionals) == 1 &&
    startswith(only(args.positionals), "jet")

if jet_only
    Pkg.activate(TEST_PROJECTS["jet"])
    Pkg.instantiate()
    include(joinpath(@__DIR__, "jet_tests.jl"))
else
    testsuite = find_tests(@__DIR__)
    filter!(testsuite) do (name, _)
        endswith(name, "_tests")
    end

    if !OSCAR_SUPPORTED
        foreach(name -> delete!(testsuite, name), OSCAR_ONLY_TESTS)
    end
    if !isempty(VERSION.prerelease) || DOWNGRADE_TEST
        delete!(testsuite, "general/aqua_tests")
    end
    if DOWNGRADE_TEST
        delete!(testsuite, "general/oscar/doctests_tests")
    end

    function test_project(name)
        if OSCAR_SUPPORTED && any(prefix -> startswith(name, prefix), OSCAR_PREFIXES)
            return TEST_PROJECTS["oscar"]
        elseif startswith(name, "jet")
            return TEST_PROJECTS["jet"]
        end
        return nothing
    end

    function test_worker(name)
        project = test_project(name)
        project === nothing && return nothing

        init_worker_code = if project == TEST_PROJECTS["oscar"]
            quote
                using Pkg
                Pkg.activate($project)
                using QECCore
                import Oscar
            end
        else
            quote
                using Pkg
                Pkg.activate($project)
            end
        end

        return addworker(; init_worker_code, exeflags=WORKER_FLAGS)
    end

    # Prepare each selected project once before workers start in parallel.
    if isnothing(args.list)
        filter_tests!(testsuite, args)
        for project in unique(test_project(name) for name in keys(testsuite))
            isnothing(project) || Pkg.activate(Pkg.instantiate, project)
        end
    end

    using QECCore
    runtests(
        QECCore,
        args;
        testsuite,
        test_worker,
        serial = ["general/aqua_tests"],
        exeflags = WORKER_FLAGS,
        init_code = :(using QECCore),
    )
end
