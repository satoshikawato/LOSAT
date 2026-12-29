#!/usr/bin/env python3
"""Build threaded WASI commands/reactors, with explicit serial compatibility."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tomllib

ROOT = Path(__file__).resolve().parents[2]
CRATE = ROOT / "LOSAT"
SPECS = {
    "serial-command": ("wasm32-wasip1", ["--bin", "losat", "--no-default-features", "--features", "no-web-abi-v1"], ["no-web-abi-v1"]),
    "threaded-command": ("wasm32-wasip1-threads", ["--bin", "losat", "--features", "wasm-threads,no-web-abi-v1"], ["parallel", "wasm-threads", "no-web-abi-v1"]),
    "threaded-reactor": ("wasm32-wasip1-threads", ["--lib", "--crate-type", "rlib,cdylib", "--features", "wasm-threads"], ["parallel", "wasm-threads"]),
    "serial-reactor": ("wasm32-wasip1", ["--lib", "--crate-type", "rlib,cdylib", "--no-default-features"], []),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reactor_crt(sysroot, triple):
    return sysroot / "lib/rustlib" / triple / "lib/self-contained/crt1-reactor.o"


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
# WASI implementation boundary: Rust 1.92's cdylib link omits startup objects. Its bundled
# crt1-reactor.o exports _initialize, which calls __wasi_init_tp and __wasm_call_ctors. Linking it as
# the entry also prevents LLD from wrapping each API/thread export with process
# constructors/destructors. This is Rust's runtime startup, never an NCBI runtime or build dependency.
# The library crate is an rlib (LOSAT/Cargo.toml): `cargo rustc` alone makes it a cdylib, and gives
# these arguments to that link and to no dependency. The rlib stays among the crate types: for a
# cdylib alone Cargo turns on the profile's LTO, which would generate the reactors' code anew.
def cargo_argv(kind, target_dir, sysroot):
    triple, options, _ = SPECS[kind]
    reactor = kind.endswith("-reactor")
    argv = ["cargo", "rustc" if reactor else "build", "--release", "--locked", "--target", triple, *options,
            "--target-dir", str(target_dir)]
    return argv + (["--", "-C", f"link-arg={reactor_crt(sysroot, triple)}", "-C", "link-arg=--entry=_initialize"] if reactor else [])


def selected_kinds(only, include_serial):
    """The kinds to build, in the order of SPECS: those of `--kind`, else the threaded ones, with the serial ones if asked."""
    return [kind for kind in SPECS if (kind in only if only else include_serial or kind.startswith("threaded-"))]


def stale_outputs(out, kinds):
    """The files in `out` that belong to a kind that is not built, by name."""
    names = [name for kind in SPECS if kind not in kinds for name in (f"losat-{kind}.wasm", f"losat-{kind}.json", f"{kind}.build.log")]
    if not any(kind.startswith("serial-") for kind in kinds):
        names.append("run_losat_wasi.js")
    return [name for name in names if (out / name).exists()]


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:173-180
# Build identity only: the shared memory's maximum is a link argument in the target
# rustflags (.cargo/config.toml). A build that lost it would silently declare Rust's 1 GiB.
def declared_maximum_pages(rustflags):
    """The `--max-memory` of the rustflags in 64 KiB pages, or None if they set none."""
    sizes = [flag.rsplit("=", 1)[1] for flag in rustflags if flag.startswith("link-arg=--max-memory=")]
    return int(sizes[-1]) // 65536 if sizes else None


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:173-180
# Host compatibility only: the threaded modules are written with the shared-memory guard
# (wasi_shared_memory.js), so that every host, browsers included, runs guarded bytes (release
# v0.2.0 DECISIONS 52). The guard exits 1, and the build fails, when it declines an encoding,
# finds nothing to guard or cannot verify its output; nothing unguarded is written.
def write_artifact(node, kind, built, destination):
    """Writes the artifact of `kind` to `destination`; returns the guard's record of a threaded one, else None."""
    if kind.startswith("threaded-"):
        return json.loads(subprocess.check_output(
            [node, str(CRATE / "tests/wasi_shared_memory.js"), "guard", str(built), str(destination)], text=True))
    shutil.copyfile(built, destination)
    return None


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
# Artifact identity belongs to the host ABI, not to any NCBI implementation.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--target-dir", type=Path, required=True)
    parser.add_argument("--node", default="node")
    parser.add_argument("--reverse-order", action="store_true")
    # NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1290-1296
    # Serial artifacts are an explicit compatibility build, not the default.
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--include-serial", action="store_true",
                           help="also build serial command/reactor compatibility artifacts")
    selection.add_argument("--kind", action="append", choices=list(SPECS),
                           help="build only this artifact (repeat for more), for example serial-reactor")
    args = parser.parse_args()
    kinds = selected_kinds(args.kind, args.include_serial)
    serial = any(kind.startswith("serial-") for kind in kinds)
    out, target = args.output_dir.resolve(), args.target_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    # NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
    # Do not silently mix outputs of an older build into the bundle that artifacts.json lists.
    stale = stale_outputs(out, kinds)
    if stale:
        parser.error(f"output directory contains files that this build does not write ({', '.join(stale)}); use a fresh "
                     "directory, or build their kinds too (--include-serial, or --kind once for each)")
    config = tomllib.loads((CRATE / ".cargo/config.toml").read_text())
    rust = subprocess.check_output(["rustc", "-vV"], cwd=CRATE, text=True)
    sysroot = Path(subprocess.check_output(["rustc", "--print", "sysroot"], cwd=CRATE, text=True).strip())
    node = subprocess.check_output([args.node, "-p", "JSON.stringify(process.versions)"], text=True)
    recorded, identities = {}, {}
    for kind in reversed(kinds) if args.reverse_order else kinds:
        triple, _, features = SPECS[kind]
        argv = cargo_argv(kind, target / kind, sysroot)
        with (out / f"{kind}.build.log").open("w") as log:
            subprocess.run(argv, cwd=CRATE, stdout=log, stderr=subprocess.STDOUT, check=True)
        for previous, expected in recorded.items():
            if digest(previous) != expected:
                raise RuntimeError(f"build overwrote another artifact: {previous}")
        # The reactor is the cdylib of the library crate `losat` and the command is the `losat`
        # binary; both are `release/losat.wasm`, and each build names its target (`--lib` or
        # `--bin losat`, SPECS) so that Cargo copies only that one there.
        built = target / kind / triple / "release" / "losat.wasm"
        destination = out / f"losat-{kind}.wasm"
        guard = write_artifact(args.node, kind, built, destination)
        # The identity is the written artifact's (the guard keeps the imports, exports and memory).
        identity = json.loads(subprocess.check_output([args.node, str(CRATE / "tests/wasi_artifact.js"), str(destination), kind], text=True))
        expected_maximum = declared_maximum_pages(config["target"][triple]["rustflags"])
        if expected_maximum is not None and identity["memory"]["maximum"] != expected_maximum:
            raise RuntimeError(f"{kind}: the module declares a memory maximum of {identity['memory']['maximum']} pages, "
                               f"the rustflags ask for {expected_maximum}")
        if guard is not None:
            if guard.get("cells_base", 0) < 1_048_576:
                raise RuntimeError(
                    f"{kind}: the threaded module lacks a __losat_wasm_guard_cells reservation "
                    f"at or above 1048576 bytes (cells_base={guard.get('cells_base')})"
                )
            identity["shared_memory_guard"] = {"unguarded_sha256": guard["input_sha256"], "version": guard["version"],
                                               "fill": guard["fill"], "copy": guard["copy"], "grow": guard["grow"], "atomic": guard["atomic"],
                                               "atomic_helpers": guard["atomic_helpers"], "cells_base": guard["cells_base"],
                                               "guard_sha256": guard["guard_sha256"]}
        recorded[built] = digest(built)
        identity.update(target=triple, features=features, rust=rust, node=json.loads(node),
                        argv=argv, cwd=str(CRATE), target_rustflags=config["target"][triple]["rustflags"],
                        reactor_link_args=["<rust-sysroot>/lib/rustlib/<target>/lib/self-contained/crt1-reactor.o", "--entry=_initialize"] if kind.endswith("reactor") else [],
                        environment={k: v for k, v in os.environ.items() if k.startswith(("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_RUSTFLAGS"))},
                        reactor_crt_sha256=digest(reactor_crt(sysroot, triple)) if kind.endswith("reactor") else None,
                        cargo_lock_sha256=digest(CRATE / "Cargo.lock"), build_rs_sha256=digest(CRATE / "build.rs"))
        (out / f"losat-{kind}.json").write_text(json.dumps(identity, indent=2) + "\n")
        identities[kind] = identity
        print(f"{kind}: {identity['sha256']}", flush=True)
    runtime_files = {}
    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:173-180
    runtime_names = ["run_losat_wasi_threads.js", "wasi_thread_host.js", "wasi_thread_worker.js", "wasi_artifact.js", "wasi_shared_memory.js", "wasi_files.js"]
    if serial:
        runtime_names.append("run_losat_wasi.js")
    for name in runtime_names:
        shutil.copyfile(CRATE / "tests" / name, out / name)
        runtime_files[name] = digest(out / name)
    (out / "runtime-files.json").write_text(json.dumps(runtime_files, indent=2) + "\n")
    (out / "artifacts.json").write_text(json.dumps(identities, indent=2) + "\n")


if __name__ == "__main__":
    main()
