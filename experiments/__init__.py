import os


def default_workers():
    """Process-pool size for the experiments: $LMPSENS_WORKERS if set (e.g. on a cluster), else 4 (the per-process core cap).
    On the development laptop (i9-13900H, 20 logical CPUs) throughput stops rising at 10-12 workers
    (results/pool_throughput); more only slow each task down."""
    return int(os.environ.get("LMPSENS_WORKERS", min(4, os.process_cpu_count())))
