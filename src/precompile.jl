PrecompileTools.@compile_workload begin
    warmup()
    warmupdocumented()
    warmuptwotone()
    warmuptransient()
    warmuppoles()
    warmupfit()
    # The network parameter conversions are deliberately not part of the
    # workload: compiling every conversion for every input shape is a large
    # fraction of the total precompile time, while a cold first call of any
    # one conversion is cheap.
    warmupconnect()
end
