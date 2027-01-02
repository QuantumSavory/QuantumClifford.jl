# A GC/GIL deadlock can stall even a Julia timer. Enforce the timeout from the parent.
script = joinpath(@__DIR__, "concurrent_decoding.jl")
project = dirname(Base.active_project())
threads = clamp(Threads.nthreads(), 2, 4)
cmd = `$(Base.julia_cmd()) --project=$project --threads=$threads $script`
proc = run(pipeline(cmd; stdout, stderr); wait=false)
if timedwait(() -> process_exited(proc), 600) == :timed_out
    kill(proc, Base.SIGKILL)
    wait(proc)
    error("Python decoder concurrency test timed out")
end
@test success(proc)
