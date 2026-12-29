#!/usr/bin/env python3
"""Build the two LOSAT Web reactors (docs/web/abi_v2.md §2) and record their identity.

- losat-web-serial.wasm   wasm32-wasip1          no engine features
- losat-web-threads.wasm  wasm32-wasip1-threads  LOSAT `parallel` + `wasm-threads`

Each artifact gets a JSON record with the fields that LOSAT/tests/build_wasi_artifacts.py
records for the engine's own reactors, and artifacts.json adds the build identity check
(tools/check_build_identity.py, plan TD-6). Scripts that call cargo need
RUSTUP_TOOLCHAIN=1.92.0 in environments whose default toolchain differs.

The builds replace the checkout path and CARGO_HOME in the modules' source paths with
fixed names (`--remap-path-prefix`, plan TD-11), so that a published module carries no
path of the build machine. The flags are passed with `cargo --config`, which Cargo appends
to the rustflags of .cargo/config.toml; the identity check compares that file.

Usage: build_reactors.py --target-dir DIR --output-dir DIR [--node node]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

ADAPTER = Path(__file__).resolve().parents[1]
ROOT = ADAPTER.parents[1]
ENGINE = ROOT / "LOSAT"
SPECS = {
    "serial": ("wasm32-wasip1", ["--lib"], [], "serial-reactor"),
    "threads": ("wasm32-wasip1-threads", ["--lib", "--features", "threads"], ["parallel", "wasm-threads"], "threaded-reactor"),
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def declared_maximum_pages(rustflags: list[str]) -> int | None:
    """The `--max-memory` of the rustflags in 64 KiB pages, or None if they set none."""
    sizes = [flag.rsplit("=", 1)[1] for flag in rustflags if flag.startswith("link-arg=--max-memory=")]
    return int(sizes[-1]) // 65536 if sizes else None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--target-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--node", default="node")
    args = parser.parse_args()
    out, target = args.output_dir.resolve(), args.target_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)

    identity_check = subprocess.run([sys.executable, str(ADAPTER / "tools/check_build_identity.py")],
                                    capture_output=True, text=True)
    identity = json.loads(identity_check.stdout)
    if identity_check.returncode != 0:
        print(identity_check.stdout, end="")
        raise SystemExit(f"build identity check failed: {identity['failures']}")

    config = tomllib.loads((ADAPTER / ".cargo/config.toml").read_text())
    rust = subprocess.check_output(["rustc", "-vV"], cwd=ADAPTER, text=True)
    sysroot = Path(subprocess.check_output(["rustc", "--print", "sysroot"], cwd=ADAPTER, text=True).strip())
    node = json.loads(subprocess.check_output([args.node, "-p", "JSON.stringify(process.versions)"], text=True))
    records = {}
    cargo_home = Path(os.environ.get("CARGO_HOME", Path.home() / ".cargo"))
    remap = [f"--remap-path-prefix={ROOT}=/losat", f"--remap-path-prefix={cargo_home}=/cargo"]
    crts = {triple: sysroot / "lib/rustlib" / triple / "lib/self-contained/crt1-reactor.o"
            for triple, _, _, _ in SPECS.values()}
    # Rust's cdylib link omits the reactor start-up object, whose `_initialize` runs the C library's and
    # the module's constructors; as the entry it also keeps LLD from wrapping every export with them
    # (LOSAT/tests/build_wasi_artifacts.py, `cargo_argv`, links LOSAT's own reactors in the same way).
    # `cargo rustc` gives the arguments to this crate's link alone.
    argvs = {name: ["cargo", "rustc", "--release", "--locked", "--target", triple, *options,
                    "--target-dir", str(target / name),
                    "--config", f"target.{triple}.rustflags={json.dumps(remap)}",
                    "--", "-C", f"link-arg={crts[triple]}", "-C", "link-arg=--entry=_initialize"]
             for name, (triple, options, _, _) in SPECS.items()}
    # Both builds run at once: most of each is the single-threaded fat-LTO link of one module
    # (codegen-units = 1), so in series they left the other CPUs idle. On 4 CPUs (2026-11-12,
    # dev 2d9093089) the two took 4.3 min at once against 7.6 in series, with the same bytes;
    # their peaks add up (3.1 + 4.0 GB). Each target directory and log is its own.
    builds = {}
    for name, argv in argvs.items():
        log = (out / f"{name}.build.log").open("w")
        builds[name] = (subprocess.Popen(argv, cwd=ADAPTER, stdout=log, stderr=subprocess.STDOUT), log)
    failed = []
    for name, (process, log) in builds.items():
        if process.wait() != 0:
            failed.append(name)
        log.close()
    if failed:
        for name in failed:
            print((out / f"{name}.build.log").read_text(), end="")
        raise SystemExit(f"the build of {', '.join(failed)} failed (logs: {out})")
    for name, (triple, options, features, kind) in SPECS.items():
        argv = argvs[name]
        built = target / name / triple / "release/losat_web_adapter.wasm"
        artifact = json.loads(subprocess.check_output(
            [args.node, str(ENGINE / "tests/wasi_artifact.js"), str(built), kind], text=True))
        # The shared memory's maximum is a link argument in the rustflags (plan TD-7); a
        # build that lost it would silently declare Rust's default of 1 GiB.
        expected_maximum = declared_maximum_pages(config["target"][triple]["rustflags"])
        if expected_maximum is not None and artifact["memory"]["maximum"] != expected_maximum:
            raise SystemExit(f"{name}: the module declares a memory maximum of {artifact['memory']['maximum']} pages, "
                             f"the rustflags ask for {expected_maximum}")
        destination = out / f"losat-web-{name}.wasm"
        shutil.copyfile(built, destination)
        artifact.update(
            artifact=destination.name, target=triple, engine_features=features, rust=rust, node=node,
            argv=argv, cwd=str(ADAPTER), target_rustflags=config["target"][triple]["rustflags"],
            reactor_link_args=["<rust-sysroot>/lib/rustlib/<target>/lib/self-contained/crt1-reactor.o",
                               "--entry=_initialize"],
            environment={k: v for k, v in os.environ.items()
                         if k.startswith(("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_RUSTFLAGS"))},
            reactor_crt_sha256=digest(crts[triple]),
            cargo_lock_sha256=digest(ADAPTER / "Cargo.lock"),
            engine_cargo_lock_sha256=digest(ENGINE / "Cargo.lock"),
            build_rs_sha256=digest(ENGINE / "build.rs"),
            # The checkout path changes the module bytes through Cargo's metadata hash of
            # the path dependency, although no path is embedded (docs/web/abi_v2.md §2).
            checkout=str(ROOT),
            cargo_home=str(cargo_home),
            remap_path_prefix=remap,
        )
        (out / f"losat-web-{name}.json").write_text(json.dumps(artifact, indent=2) + "\n")
        records[name] = artifact
        print(f"{destination.name}: {artifact['sha256']}", flush=True)
    (out / "artifacts.json").write_text(json.dumps({"artifacts": records, "build_identity": identity},
                                                   indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
