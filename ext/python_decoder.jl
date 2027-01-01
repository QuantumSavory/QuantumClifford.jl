function _with_python_decoder(f)
    @lock QuantumClifford.ECC._python_decoder_lock PythonCall.GIL.lock(f)
end
