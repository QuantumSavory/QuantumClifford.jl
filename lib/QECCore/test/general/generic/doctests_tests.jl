@testset "Doctests" begin
    using Documenter
    using QECCore
    using QuantumClifford

    extensions = []

    import Nemo
    push!(extensions, Base.get_extension(QECCore, :QECCoreNemoExt))

    oscar_ext = Base.get_extension(QECCore, :QECCoreOscarExt)
    if !isnothing(oscar_ext)
        push!(extensions, oscar_ext)
    end

    ENV["LINES"] = 80    # for forcing `displaysize(io)` to be big enough
    ENV["COLUMNS"] = 80
    DocMeta.setdocmeta!(QECCore, :DocTestSetup, :(using QECCore; using QuantumClifford); recursive=true)
    modules = [QECCore, extensions...]
    doctestfilters = [r"(QECCore\.|)"]
    doctest(nothing, modules;
            doctestfilters
            #fix=true
           )
end
