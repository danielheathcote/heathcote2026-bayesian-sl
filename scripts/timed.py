"""Run a command; print its wall time and the peak memory of its largest process."""
import resource, subprocess, sys, time
start = time.perf_counter()
code = subprocess.call(sys.argv[1:])
peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6
print(f"wall {time.perf_counter() - start:.0f} s, largest process {peak:.1f} GB", flush=True)
sys.exit(code)
