# Stopped at user request

The user instructed that AVX-512 must not be used. The Newton8 experiment is cancelled. The two runtime/test files are restored exactly to baseline bbe7bb8e30dffed6deb3aa1f1b7a42498f83a038. The workflow uses its existing concurrency group to cancel the earlier run, and performs no compilation, tests or benchmarks. No speed or parity claim is made for the cancelled experiment. Further work uses AVX2/plain F4 only.
