"""Joint scale check on the unchanged binaries from the initial integrated build."""
import argparse
import bench

# Increase the database size and query count together. This is independent
# of the input-specific timing results from the original measurement jobs.
bench.CASES["both"] = (50_000_000, 4096, (30,))
bench.RESULTS.mkdir(exist_ok=True)
bench.bench("both", argparse.Namespace(threads=4, reps=3, mib=64))
