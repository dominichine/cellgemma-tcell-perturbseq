"""One-shot follow-up. All clocks start outside Modal, even on a preemption."""

import json
import math
import os
from pathlib import Path
import time

from .token_study import require

ENV = "research"
NAME = "cellgemma-token-sensitivity"
STARTUP, EXECUTION, SHUTDOWN = 300, 3900, 300
TOTAL = STARTUP + EXECUTION + SHUTDOWN
BATCH, SAVE, LOAD = 900, 45, 240
RATE, RESERVE, CAP = 0.00074, 1.50, 5.00
POLICY = dict(startup=STARTUP, execution=EXECUTION, shutdown=SHUTDOWN, batch=BATCH,
              checkpoint=SAVE, load=LOAD, max_seconds=TOTAL, usd_per_sec=RATE,
              reserve_usd=RESERVE, cap_usd=CAP, gpu="L40S", cores=8, gib=32, retries=0,
              containers=1, invocations=1, batch_size=120, batches=4)


def check_rates(rates):
    gpu, cpu, mem, egress, storage = (
        float(rates[k]) for k in ("gpu_hour_cost_l40s", "cpu_hour_cost", "mem_gib_hour_cost",
                                  "egress_gib_cost", "volume_storage_gib_month_cost"))
    require(all(math.isfinite(x) and x >= 0 for x in (gpu, cpu, mem, egress, storage))
            and min(gpu, cpu, mem) > 0 and egress <= .04 and storage <= .09,
            "Unknown or changed charges")
    hourly = gpu + 8 * cpu + 32 * mem
    require(hourly <= RATE * 3600, "Worker rate exceeds bound")
    return hourly


def check_budget(ledger, now, seconds, *, startup=False):
    start, end = ledger["start"], ledger["deadline"]
    cost, as_of = ledger["prior_usd"], ledger["checked_at"]
    require(all(math.isfinite(x) for x in (start, end, cost, as_of, now, seconds))
            and cost >= 0 and 0 <= start - as_of <= 60 and 0 <= now - start
            and end == start + TOTAL and seconds >= 0, "Invalid ledger or stale preflight")
    require(not startup or now < start + STARTUP, "Startup deadline")
    require(now + seconds + SHUTDOWN <= end, "Insufficient time for whole stage and shutdown")
    # Reserve even unused time. Delayed billing never frees capacity or extends the run.
    require(cost + (end - start) * RATE + RESERVE < CAP, "Insufficient money")


def claim_worker(store, ledger, now):
    check_budget(ledger, now, LOAD + BATCH + SAVE, startup=True)
    require(store.put("entered", ledger["run_id"], skip_if_exists=True),
            "Duplicate worker or preemption")


def save_json(path: Path, obj, *, exclusive=False):
    """Write the one-shot ledger exclusively. Replace transient status atomically."""
    path.parent.mkdir(exist_ok=True, parents=True)
    dest = path if exclusive else path.with_suffix(".tmp")
    with dest.open("x" if exclusive else "w") as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    if not exclusive:
        dest.replace(path)


def reserve(path, run_id, checked_at, prior_usd, manifest_sha, image_id, hourly, clock=time.time):
    start = clock()
    ledger = dict(run_id=run_id, start=start, deadline=start + TOTAL, prior_usd=prior_usd,
                  checked_at=checked_at, manifest_sha=manifest_sha, image_id=image_id,
                  hourly=hourly, max_usd=TOTAL * RATE + RESERVE + prior_usd)
    require(math.isfinite(hourly) and 0 < hourly <= RATE * 3600, "Hourly rate")
    check_budget(ledger, start, STARTUP + EXECUTION, startup=True)
    save_json(path, ledger, exclusive=True)
    return ledger


def watchdog(ledger, progress, now):
    check_budget(ledger, now, 0)
    if progress is None:
        require(now < ledger["start"] + STARTUP, "No worker claim before startup limit")
        return
    require(progress["run_id"] == ledger["run_id"] and
            ledger["start"] <= progress["at"] <= now + 5, "Ambiguous worker status")
    duration = {"prepare": STARTUP, "load": LOAD, "generate": BATCH, "save": SAVE,
                "done": SAVE}[progress["stage"]]
    require(now < progress["at"] + duration + 5, "Stalled worker")


def stop_and_verify(app_id, name, info, stop, containers, sleep=time.sleep):
    """Resolve and stop only the exact ephemeral app bound to this launch."""
    for attempt in range(12):
        status = info(app_id)
        require(status["app_id"] == app_id and status["description"] == name,
                "Refusing to stop unrelated app")
        state = status["lifecycle"]["state"]
        if state == "stopped" and containers(app_id) == []:
            return
        if state not in ("stopped", "stopping"):
            stop(app_id)
        sleep(2)
    raise RuntimeError("Worker shutdown not verified")
