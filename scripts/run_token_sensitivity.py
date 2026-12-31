"""Dry run by default. Only --execute can submit a single ephemeral follow-up."""

import argparse
from datetime import datetime, timedelta, timezone
from decimal import Decimal
import json
from multiprocessing import get_context
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid

from tcell_perturb.token_budget import (
    BATCH, ENV, EXECUTION, LOAD, NAME, SAVE, STARTUP, check_budget, check_rates, reserve,
    save_json, stop_and_verify, watchdog,
)
from tcell_perturb.token_scores import freeze, public_plan, validate_batch
from tcell_perturb.token_study import PRIVATE, PUBLIC, ROOT, load_result, require
from tcell_perturb.token_worker import run_worker

LEDGER = PRIVATE / "ledger.json"
PROGRESS = PRIVATE / "progress.json"
APP = PRIVATE / "app.json"
PLAN = PUBLIC / "plan.json"


def cli(*args, parse=True):
    command = [str(Path(sys.executable).with_name("modal")), *args]
    result = subprocess.run(command + (["--json"] if parse else []), capture_output=True,
                            timeout=10, text=True)
    if parse:
        result.check_returncode()
        return json.loads(result.stdout)
    # A racing automatic shutdown is also possible. Verify using a separate query.
    return result.returncode


def info(app_id):
    return cli("app", "info", app_id, "--env", ENV)


def containers(app_id):
    return cli("container", "list", "--app-id", app_id, "--env", ENV)


def billing(start):
    day = datetime.fromtimestamp(start, timezone.utc).date()
    end = datetime.now(timezone.utc).date() + timedelta(days=1)
    return cli("billing", "report", "--start", str(day), "--end", str(end), "--show-resources")


def research_apps():
    return cli("app", "list", "--env", ENV)


def name_for(ledger):
    return NAME + "-" + ledger["run_id"]


def reconcile(ledger):
    name = name_for(ledger)
    if APP.exists():
        app_id = json.loads(APP.read_text())["app_id"]
    else:
        matches = [r["app_id"] for r in research_apps() if r["description"] == name]
        require(len(matches) == 1, "Cannot confirm app ID")
        app_id = matches[0]
        save_json(APP, dict(app_id=app_id), exclusive=True)
    stop_and_verify(app_id, name, info,
                    lambda uid: cli("app", "stop", uid, "--env", ENV, "--yes", parse=False),
                    containers)
    print("Verified stopped and zero containers", flush=True)
    save_json(PRIVATE / "shutdown.json", dict(stopped=True, containers=0, verified_at=time.time()))
    costs = {}
    for row in billing(ledger["start"]):
        if row["object_id"] != app_id:
            continue
        require(row["environment"] == ENV and row["description"] == name, "Billing identity")
        cost = Decimal(row["cost"])
        require(cost.is_finite() and cost >= 0, "Invalid billing data")
        key = row["resource"]
        costs[key] = costs.get(key, Decimal(0)) + cost
    receipt = dict(as_of=time.time(), resource_usd={k: str(v) for k, v in costs.items()},
                   total_usd=str(sum(costs.values())), status="reported to date")
    save_json(PRIVATE / "charges.json", receipt)
    print(receipt)


def definition(image_id, name):
    import modal

    image = modal.Image.from_id(image_id).add_local_python_source("tcell_perturb")
    volumes = {path: modal.Volume.from_name(volume, environment_name=ENV).read_only()
               for path, volume in (("/model_vol", "bio-counterexamples-round2"),
                                    ("/vol", "cellgemma-tcell-study1"))}
    app = modal.App(name)
    worker = app.function(
        image=image, gpu="L40S", cpu=(8., 8.), memory=(32768, 32768), volumes=volumes,
        retries=0, max_containers=1, min_containers=0, buffer_containers=0,
        startup_timeout=STARTUP, timeout=EXECUTION, single_use_containers=True,
        block_network=True, include_source=False,
    )(run_worker)
    return app, worker


def preflight():
    """Read-only. Resolve the previous image, prove access to app and billing queries."""
    import modal

    require(modal.__version__ == "1.7.1", "Unexpected SDK")
    old = load_result("study1_final_modal_billing")
    previous, = [uid for uid, row in old["by_app_usd"].items()
                 if row["description"] == "cellgemma-study1-phase3-eval-infer"]
    require(info(previous)["lifecycle"]["state"] == "stopped" and containers(previous) == [],
            "App verification unavailable")
    prior = modal.App.lookup(previous).info()
    fn = modal.Function.from_id(prior.functions["run_phase3_eval_gpu"])
    image_id = fn.info().image_info.image_id
    require(image_id.startswith("im-"), "Cached image required")
    definition(image_id, NAME)  # No app.run, build, deploy or invocation.
    checked = time.time()
    require(not any(NAME in str(r) for r in research_apps()), "Previous app found")
    bills = billing(checked - 86400)
    require(any(r["object_id"] == previous and r["resource"] == "L40S" for r in bills)
            and not any(NAME in r["description"] for r in bills), "Ambiguous prior billing")
    hourly = check_rates(cli("billing", "rates"))
    return checked, image_id, hourly


def checkpoint(store, manifest, next_batch):
    progress = store.get("progress")
    if progress:
        save_json(PROGRESS, progress)
    while next_batch < 4:
        blob = store.get(f"batch{next_batch}")
        if blob is None:
            break
        validate_batch(blob, next_batch, manifest)
        path = PRIVATE / f"batch{next_batch}.json.gz"
        tmp = path.with_suffix(".tmp")
        with tmp.open("xb") as f:
            f.write(blob)
            f.flush()
            os.fsync(f.fileno())
        tmp.replace(path)
        next_batch += 1
        print(f"{120 * next_batch}/480 validated and checkpointed", flush=True)
    return next_batch


def submit(ledger):
    import modal

    manifest = json.loads((PRIVATE / "manifest.json").read_text())
    require(public_plan(manifest)["manifest_sha256"] == ledger["manifest_sha"], "Manifest changed")
    app, worker = definition(ledger["image_id"], name_for(ledger))
    check_budget(ledger, time.time(), STARTUP + LOAD + BATCH + SAVE, startup=True)
    with modal.Dict.ephemeral(environment_name=ENV) as store, app.run(environment_name=ENV):
        require(app.app_id, "Missing app ID")
        save_json(APP, dict(app_id=app.app_id), exclusive=True)
        require(info(app.app_id)["description"] == name_for(ledger), "Wrong app")
        check_budget(ledger, time.time(), LOAD + BATCH + SAVE, startup=True)
        call = worker.spawn(manifest, ledger, store)
        next_batch = 0
        try:
            while True:
                next_batch = checkpoint(store, manifest, next_batch)
                try:
                    count = call.get(timeout=5)
                except modal.exception.FunctionTimeoutError:
                    raise
                except (modal.exception.TimeoutError, TimeoutError):
                    continue
                require(count == 480, "Partial completion")
                break
        finally:
            next_batch = checkpoint(store, manifest, next_batch)
            runtime = store.get("runtime")
            if runtime:
                save_json(PRIVATE / "runtime.json", runtime)
            save_json(PRIVATE / "validation.json", dict(prompts=store.get("validated_prompts", 0)))
        require(next_batch == 4, "Missing checkpoints")


def launch(manifest):
    require(not LEDGER.exists() and not (PUBLIC / "cost.json").exists(), "No second launch")
    require(not subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT),
            "Commit before launch")
    plan = public_plan(manifest)
    require(json.loads(PLAN.read_text()) == plan, "Different plan")
    checked, image_id, hourly = preflight()
    ledger = reserve(LEDGER, uuid.uuid4().hex[:12], checked, 0., plan["manifest_sha256"],
                     image_id, hourly)
    save_json(PRIVATE / "manifest.json", manifest, exclusive=True)
    # The parent runs independently of SDK submission, GPU code and blocking RPCs.
    process = get_context("spawn").Process(target=submit, args=(ledger,))
    monotonic_start = time.monotonic()
    process.start()
    try:
        last = None
        while process.is_alive():
            now = max(time.time(), ledger["start"] + time.monotonic() - monotonic_start)
            progress = json.loads(PROGRESS.read_text()) if PROGRESS.exists() else None
            watchdog(ledger, progress, now)
            if progress != last:
                print("Worker", progress["stage"], round(now - ledger["start"]), "s", flush=True)
                last = progress
            process.join(1)
        require(process.exitcode == 0, "Submission or worker failed. Do not relaunch.")
    finally:
        if process.is_alive():
            process.kill()
            process.join(3)
        reconcile(ledger)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--execute", action="store_true", help="Paid, one shot, requires committed plan")
    flags.add_argument("--freeze", action="store_true", help="Write public plan locally")
    flags.add_argument("--reconcile", action="store_true", help="Stop/check only the recorded app")
    args = parser.parse_args()
    if args.reconcile:
        reconcile(json.loads(LEDGER.read_text()))
        return
    manifest, *_ = freeze()
    plan = public_plan(manifest)
    print("Verified", plan["prompts"], "prompts, max input", plan["max_input"],
          "and all historical groups", flush=True)
    if args.execute:
        launch(manifest)
    elif args.freeze:
        save_json(PLAN, plan, exclusive=True)
    else:
        require(json.loads(PLAN.read_text()) == plan, "Plan drift")
        print("Dry run only. No network calls.")


if __name__ == "__main__":
    main()
