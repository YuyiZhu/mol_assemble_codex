"""Ordered, per-run final-product work. Only the caller owns the database."""
from __future__ import annotations

import multiprocessing as mp
import os
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from math import ceil

from . import selection
from .config import AssemblyConfig


def _init_final_worker():
    # Limit external xTB calls without mutating the parent or the arm workers.
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"


def _run_chunk(fn, items, config):
    counts = Counter()
    return [fn(item, config, counts) for item in items], counts


class FinalRunner:
    """Reuse one pool across all terminal batches of one assembly run."""

    def __init__(self, config: AssemblyConfig, stats: dict):
        self.workers = config.final_workers or min(8, os.cpu_count() or 1)
        self.chunk_size = config.final_chunk_size
        # Large fragment lists and arm rules are irrelevant to terminal jobs.
        self.config = replace(config, fragment_ids=None, roles={}, layer_rules={})
        self.stats = stats
        stats.update(final_workers=self.workers, final_chunk_size=self.chunk_size)
        self.pool = None

    def __enter__(self):
        if self.workers > 1:
            # The symmetric engine already has live threads and an open SQLite connection.
            # Start clean workers and let the executor launch them on first use.
            self.pool = ProcessPoolExecutor(max_workers=self.workers, mp_context=mp.get_context("spawn"),
                                            initializer=_init_final_worker)
        return self

    def __exit__(self, *_):
        if self.pool is not None:
            self.pool.shutdown(wait=True, cancel_futures=True)
            self.pool = None

    def map(self, fn, items):
        """Keep input order and split small batches even when chunk_size is large."""
        if not items:
            return
        # Avoid starting a pool for a lone terminal state. Keep xTB in a
        # worker even for a single assignment, so it inherits the thread cap.
        if self.pool is None or (len(items) == 1 and fn is not selection.refine_assignment):
            for item in items:
                yield fn(item, self.config, self.stats)
            return
        size = min(self.chunk_size, ceil(len(items) / (2 * self.workers)))
        chunks = (items[i:i + size] for i in range(0, len(items), size))
        pending = deque()
        while True:
            while len(pending) < 2 * self.workers:
                chunk = next(chunks, None)
                if chunk is None:
                    break
                pending.append(self.pool.submit(_run_chunk, fn, chunk, self.config))
            if not pending:
                break
            results, counts = pending.popleft().result()
            for key, value in counts.items():
                if isinstance(value, bool):
                    self.stats[key] = self.stats.get(key, False) or value
                else:
                    self.stats[key] = self.stats.get(key, 0) + value
            yield from results

    def isomers(self, states):
        """Bound transient RDKit geometries while grouping across the entire input."""
        if not self.config.enumerate_ez:
            yield from states
            return
        window = 2 * self.workers * self.chunk_size
        for start in range(0, len(states), window):
            batch = states[start:start + window]
            choices = self.map(selection.stereo_assignments, batch)
            jobs = [(base, variant) for base, variants in zip(batch, choices) for variant in variants]
            if all(variant is None for _, variant in jobs):
                yield from batch
                continue
            for product in self.map(selection.refine_assignment, jobs):
                if product is not None:
                    yield product
