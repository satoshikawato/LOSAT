#!/usr/bin/env python3
"""Copy seven pinned Actions ZIPs into one unpublished, dedicated evidence release.

This script never extracts or runs archive members, changes Git refs directly,
publishes a release, deletes an asset, or replaces an existing asset. A resumed
transfer must have the identical archive plan and identical asset bytes.
"""

from __future__ import annotations

import argparse
import codecs
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile


REPOSITORY = "satoshikawato/LOSAT"
EXPERIMENT_REF = "refs/heads/experiment/ncbi-compatible-integrated-20261129"
TAG = "evidence-integrated-20261129"
ANCHOR = "cc4c77f860c0dfc15d049bc624ed6793486e45cb"
BASELINE = "f58753e096b9f7e2d7021c7cec650f79d821eca6"
RUNTIME = "909486b78e1ea5f731072f63cac073dfdbece43c"
AUXILIARY = "e7ea5973f9e1fa4a57c816e6430e6d88ff96f7bd"
PROFILE = "e285bb7e4398e03c46400a800ae40ea933f772f9"
EXPECTED_ROLES = {
    "baseline-profile": (46230930194, PROFILE, "success"),
    "formal": (46232574194, RUNTIME, "success"),
    "refined-profile": (46232574194, RUNTIME, "success"),
    "native-initial-failure": (46232574194, RUNTIME, "failure"),
    "wasm-initial-failure": (46232574194, RUNTIME, "failure"),
    "native-recheck": (46234403264, AUXILIARY, "success"),
    "wasm-recheck": (46234403264, AUXILIARY, "success"),
}
TITLE = "Integrated LOSAT research evidence, 2026-11-29"
BODY_PREFIX = "Unpublished research evidence only. This is not a software release.\n\n```json\n"
BODY_SUFFIX = "\n```\n"
MAX_ZIP_BYTES = 64 * 1024 * 1024
MAX_MEMBER_BYTES = 16 * 1024 * 1024
MAX_TOTAL_BYTES = 256 * 1024 * 1024
MAX_MEMBERS = 10000
API_VERSION = "2026-03-10"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n").encode("utf-8")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for part in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(part)
    return value.hexdigest()


def hash_valid(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def positive_integer(value):
    return type(value) is int and value > 0


def member_path(name, directory=False):
    require(isinstance(name, str) and name != "", "empty archive member path")
    require("\x00" not in name and "\\" not in name and ":" not in name,
            "unsafe archive member path")
    require(all(ord(char) >= 32 and ord(char) != 127 for char in name), "control character in member path")
    name.encode("utf-8", errors="strict")
    normalized = name[:-1] if directory and name.endswith("/") else name
    parts = normalized.split("/")
    require(len(normalized) <= 512 and not PurePosixPath(normalized).is_absolute(), "invalid archive path length or root")
    require(all(part not in ("", ".", "..") and not part.endswith((" ", ".")) for part in parts),
            "unsafe archive path segment")
    require(PurePosixPath(normalized).as_posix() == normalized, "noncanonical archive path")
    return normalized


def inventory_plan(path, expected_sha256):
    require(hash_valid(expected_sha256), "a final inventory SHA256 must be supplied")
    raw = Path(path).read_bytes()
    require(digest(raw) == expected_sha256, "inventory SHA256 mismatch")
    document = json.loads(raw.decode("utf-8"))
    require(document.get("pending") == [], "inventory still has pending artifacts")
    rows = document.get("artifacts", [])
    require(len(rows) == len(EXPECTED_ROLES), "expected exactly seven source artifacts")
    roles = [row.get("role") for row in rows]
    require(len(set(roles)) == 7 and set(roles) == set(EXPECTED_ROLES), "artifact roles differ from the fixed plan")
    require(len({row.get("artifact_id") for row in rows}) == 7, "duplicate source artifact ID")
    sources = []
    total_uncompressed = 0
    for row in sorted(rows, key=lambda item: item["role"]):
        role = row["role"]
        run_id, head_sha, conclusion = EXPECTED_ROLES[role]
        require(row.get("run_id") == run_id and row.get("head_sha") == head_sha, "source run or head mismatch: " + role)
        require(row.get("job_conclusion") == conclusion, "source job conclusion mismatch: " + role)
        require(positive_integer(row.get("artifact_id")) and positive_integer(row.get("job_id")), "invalid artifact or job ID")
        require(isinstance(row.get("artifact_name"), str) and row["artifact_name"], "missing artifact name")
        value = row.get("digest", "")
        require(value.startswith("sha256:") and hash_valid(value[7:]), "invalid ZIP digest")
        require(positive_integer(row.get("zip_bytes")) and row["zip_bytes"] <= MAX_ZIP_BYTES, "invalid ZIP byte count")
        files = row.get("files", [])
        require(positive_integer(row.get("zip_file_count")) and len(files) == row["zip_file_count"] <= MAX_MEMBERS, "invalid ZIP file count")
        kept = []
        seen = set()
        for item in files:
            name = member_path(item["path"])
            require(name.casefold() not in seen, "duplicate or colliding expected member path")
            seen.add(name.casefold())
            size = item.get("bytes")
            require(type(size) is int and 0 <= size <= MAX_MEMBER_BYTES, "invalid expected member size")
            require(hash_valid(item.get("sha256")), "invalid expected member SHA256")
            kept.append({"path": name, "bytes": size, "sha256": item["sha256"]})
        total = sum(item["bytes"] for item in kept)
        require(total == row.get("zip_uncompressed_bytes"), "uncompressed byte total mismatch")
        total_uncompressed += total
        attempt = row.get("run_attempt")
        require(attempt is None or positive_integer(attempt), "invalid expected run attempt")
        sources.append({
            "role": role, "artifact_id": row["artifact_id"], "artifact_name": row["artifact_name"],
            "run_id": run_id, "run_attempt": attempt, "head_sha": head_sha,
            "job_id": row["job_id"], "job_conclusion": conclusion, "zip_sha256": value[7:],
            "zip_bytes": row["zip_bytes"], "file_count": len(kept), "uncompressed_bytes": total,
            "asset_name": role + "-artifact-" + str(row["artifact_id"]) + ".zip",
            "files": sorted(kept, key=lambda item: item["path"]),
        })
    require(total_uncompressed <= MAX_TOTAL_BYTES, "archive exceeds the bounded evidence budget")
    return {
        "schema_version": 1, "repository": REPOSITORY, "release_tag": TAG,
        "release_anchor_commit": ANCHOR, "baseline_commit": BASELINE,
        "runtime_source_commit": RUNTIME, "auxiliary_execution_commit": AUXILIARY,
        "inventory_sha256": expected_sha256, "sources": sources,
        "scope": "Research evidence; initial failed gates remain labeled failures. No software publication or speed claim.",
    }


def verify_zip(path, source):
    require(Path(path).stat().st_size == source["zip_bytes"], "downloaded ZIP size mismatch")
    require(file_digest(path) == source["zip_sha256"], "downloaded ZIP SHA256 mismatch")
    expected = {item["path"]: item for item in source["files"]}
    actual = {}
    seen = set()
    with zipfile.ZipFile(path) as archive:
        entries = archive.infolist()
        require(len(entries) <= MAX_MEMBERS, "too many ZIP entries")
        for entry in entries:
            require(entry.orig_filename == entry.filename, "truncated ZIP member name")
            is_directory = entry.is_dir()
            name = member_path(entry.filename, is_directory)
            require(name.casefold() not in seen, "duplicate or colliding ZIP member path")
            seen.add(name.casefold())
            require(entry.flag_bits & 1 == 0, "encrypted ZIP member")
            require(entry.flag_bits & 0x800 != 0 or name.isascii(), "non-UTF8 ZIP member name")
            mode = stat.S_IFMT(entry.external_attr >> 16)
            require(mode in (0, stat.S_IFDIR if is_directory else stat.S_IFREG), "nonregular ZIP member")
            if is_directory:
                require(entry.file_size == 0, "nonempty ZIP directory entry")
                continue
            require(name in expected and entry.file_size == expected[name]["bytes"], "unexpected ZIP member or size")
            require(entry.file_size <= MAX_MEMBER_BYTES, "ZIP member exceeds size bound")
            size = 0
            value = hashlib.sha256()
            decoder = codecs.getincrementaldecoder("utf-8")("strict")
            with archive.open(entry, "r") as handle:
                for part in iter(lambda: handle.read(65536), b""):
                    size += len(part)
                    require(size <= expected[name]["bytes"], "ZIP member expands past its declared size")
                    require(b"\x00" not in part, "NUL byte in text-only evidence")
                    decoder.decode(part)
                    value.update(part)
                decoder.decode(b"", final=True)
            # ZipFile checks the member CRC while its complete contents are read.
            item = {"path": name, "bytes": size, "sha256": value.hexdigest()}
            require(item == expected[name], "ZIP member SHA256 or length mismatch")
            actual[name] = item
    require(set(actual) == set(expected), "missing ZIP members")
    require(len(actual) == source["file_count"], "actual ZIP file count mismatch")
    require(sum(item["bytes"] for item in actual.values()) == source["uncompressed_bytes"], "actual ZIP byte total mismatch")
    return sorted(actual.values(), key=lambda item: item["path"])


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, request, fp, code, message, headers, new_url):
        return None


class GitHub:
    def __init__(self, token):
        require(bool(token), "missing workflow token")
        self.token = token
        self.opener = urllib.request.build_opener(NoRedirect())

    def open(self, method, url, *, authenticated=True, data=None, accept="application/vnd.github+json", content_type=None):
        parsed = urllib.parse.urlsplit(url)
        require(parsed.scheme == "https" and not parsed.username and not parsed.password and parsed.port in (None, 443), "unsafe network destination")
        if authenticated:
            require(parsed.hostname in ("api.github.com", "uploads.github.com"), "refusing token outside GitHub API hosts")
        headers = {"User-Agent": "LOSAT-evidence-archive", "Accept": accept}
        if authenticated:
            headers.update(Authorization="Bearer " + self.token, **{"X-GitHub-Api-Version": API_VERSION})
        if content_type:
            headers["Content-Type"] = content_type
        request = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            return self.opener.open(request, timeout=60)
        except urllib.error.HTTPError as error:
            return error
        except Exception:
            # Never print exception URLs: storage locations can contain signed credentials.
            raise RuntimeError("network request failed; no credential-bearing URL logged") from None

    def json(self, method, endpoint, *, body=None, missing=False):
        require(endpoint.startswith("/repos/" + REPOSITORY + "/") or endpoint == "/repos/" + REPOSITORY, "unexpected API resource")
        data = canonical(body) if body is not None else None
        with self.open(method, "https://api.github.com" + endpoint, data=data,
                       content_type="application/json" if data is not None else None) as response:
            code = response.code
            if missing and code == 404:
                return None
            require(200 <= code < 300, "GitHub API HTTP " + str(code) + " for " + method + " " + endpoint.split("?")[0])
            raw = response.read(8 * 1024 * 1024 + 1)
            require(len(raw) <= 8 * 1024 * 1024, "API response exceeds bound")
            return json.loads(raw.decode("utf-8"))

    def listing(self, endpoint):
        rows = []
        for page in range(1, 21):
            part = self.json("GET", endpoint + "?per_page=100&page=" + str(page))
            require(isinstance(part, list), "expected paginated API list")
            rows.extend(part)
            if len(part) < 100:
                return rows
        raise RuntimeError("API listing exceeds bounded page count")

    def download(self, endpoint, destination, expected_size):
        # Actions returns a storage redirect through its JSON API; a release asset
        # instead selects binary content with application/octet-stream.
        # https://docs.github.com/en/rest/actions/artifacts#download-an-artifact
        # https://docs.github.com/en/rest/releases/assets#get-a-release-asset
        action_zip = endpoint.startswith("/repos/" + REPOSITORY + "/actions/artifacts/") and endpoint.endswith("/zip")
        api_accept = "application/vnd.github+json" if action_zip else "application/octet-stream"
        with self.open("GET", "https://api.github.com" + endpoint, accept=api_accept) as response:
            if response.code == 200:
                self.copy_response(response, destination, expected_size)
                return
            require(response.code == 302, "GitHub download HTTP " + str(response.code))
            location = response.headers.get("Location", "")
        parsed = urllib.parse.urlsplit(location)
        host = parsed.hostname or ""
        allowed = (".blob.core.windows.net", ".amazonaws.com", ".githubusercontent.com", ".github.com")
        require(any(host.endswith(suffix) for suffix in allowed), "unexpected storage host")
        # Deliberately build a second request without Authorization. No redirect is
        # followed automatically, and neither the signed URL nor token is recorded.
        with self.open("GET", location, authenticated=False, accept="application/octet-stream") as storage:
            require(storage.code == 200, "storage download HTTP " + str(storage.code))
            self.copy_response(storage, destination, expected_size)

    @staticmethod
    def copy_response(response, destination, expected_size):
        seen = 0
        with Path(destination).open("wb") as handle:
            for part in iter(lambda: response.read(65536), b""):
                seen += len(part)
                require(seen <= expected_size, "download exceeds pinned size")
                handle.write(part)
        require(seen == expected_size, "download length differs from pinned size")

    def upload(self, release_id, name, path):
        url = "https://uploads.github.com/repos/" + REPOSITORY + "/releases/" + str(release_id) + "/assets?name=" + urllib.parse.quote(name, safe="")
        data = Path(path).read_bytes()
        content_type = "application/zip" if name.endswith(".zip") else "application/octet-stream"
        with self.open("POST", url, data=data, content_type=content_type) as response:
            require(response.code == 201, "asset upload HTTP " + str(response.code) + "; no overwrite or deletion attempted")
            return json.loads(response.read(1024 * 1024).decode("utf-8"))


def verify_api_sources(api, plan):
    base = "/repos/" + REPOSITORY
    repository = api.json("GET", base)
    require(repository.get("full_name") == REPOSITORY and repository.get("default_branch") == "main", "repository or default branch changed")
    current = api.json("GET", base + "/git/ref/heads/main")
    require(current.get("object", {}).get("sha") == ANCHOR and current["object"].get("type") == "commit", "default-branch anchor changed; re-review required")
    runs = {}
    observations = []
    for source in plan["sources"]:
        run_id = source["run_id"]
        run = runs.setdefault(run_id, None)
        if run is None:
            run = api.json("GET", base + "/actions/runs/" + str(run_id))
            runs[run_id] = run
        require(run.get("id") == run_id and run.get("head_sha") == source["head_sha"] and run.get("status") == "completed", "source workflow identity or completion mismatch")
        if source["run_attempt"] is not None:
            require(run.get("run_attempt") == source["run_attempt"], "source workflow attempt changed")
        artifact = api.json("GET", base + "/actions/artifacts/" + str(source["artifact_id"]))
        require(artifact.get("id") == source["artifact_id"] and artifact.get("name") == source["artifact_name"], "API artifact identity mismatch")
        require(artifact.get("expired") is False and artifact.get("size_in_bytes") == source["zip_bytes"] and artifact.get("digest") == "sha256:" + source["zip_sha256"], "API artifact size, digest, or expiry mismatch")
        owner = artifact.get("workflow_run", {})
        require(owner.get("id") == run_id and owner.get("head_sha") == source["head_sha"], "artifact belongs to another run or head")
        require(owner.get("repository_id") == repository.get("id") and owner.get("head_repository_id") == repository.get("id"), "artifact repository identity mismatch")
        job = api.json("GET", base + "/actions/jobs/" + str(source["job_id"]))
        require(job.get("id") == source["job_id"] and job.get("run_id") == run_id and job.get("head_sha") == source["head_sha"], "source job identity mismatch")
        require(job.get("status") == "completed" and job.get("conclusion") == source["job_conclusion"], "source job has an unexpected conclusion")
        observations.append({"role": source["role"], "artifact_id": artifact["id"], "api_digest": artifact["digest"],
                             "api_zip_bytes": artifact["size_in_bytes"], "run_id": run_id,
                             "run_attempt": run.get("run_attempt"), "run_conclusion": run.get("conclusion"),
                             "job_id": job["id"], "job_conclusion": job["conclusion"], "head_sha": run["head_sha"]})
    return observations


def workflow_context():
    require(os.environ.get("GITHUB_REPOSITORY") == REPOSITORY and os.environ.get("GITHUB_REF") == EXPERIMENT_REF, "archive is restricted to the reviewed experiment branch")
    require(os.environ.get("GITHUB_EVENT_NAME") == "push", "archive bootstrap must be the reviewed own-file push")
    head = os.environ.get("GITHUB_SHA", "")
    require(re.fullmatch(r"[0-9a-f]{40}", head) is not None, "missing archive workflow commit")
    return {"repository": REPOSITORY, "head_sha": head, "run_id": int(os.environ["GITHUB_RUN_ID"]),
            "run_attempt": int(os.environ["GITHUB_RUN_ATTEMPT"]), "workflow_ref": os.environ.get("GITHUB_WORKFLOW_REF"),
            "helper_sha256": file_digest(__file__)}


def draft_release(api, plan_sha, context):
    base = "/repos/" + REPOSITORY
    matching = [row for row in api.listing(base + "/releases") if row.get("tag_name") == TAG]
    require(len(matching) <= 1, "multiple releases share the evidence tag")
    tag = api.json("GET", base + "/git/ref/tags/" + TAG, missing=True)
    if matching:
        release = matching[0]
        require(release.get("draft") is True and release.get("prerelease") is True and release.get("target_commitish") == ANCHOR and release.get("name") == TITLE, "refusing a release that is not the same evidence draft")
        body = release.get("body", "")
        require(body.startswith(BODY_PREFIX) and body.endswith(BODY_SUFFIX), "existing draft lacks the owned archive record")
        record = json.loads(body[len(BODY_PREFIX):-len(BODY_SUFFIX)])
        require(record.get("archive_plan_sha256") == plan_sha and record.get("release_anchor_commit") == ANCHOR, "existing draft has a different archive plan")
        require(record.get("origin_workflow", {}).get("helper_sha256") == context["helper_sha256"], "resumed helper differs from the draft's reviewed helper")
        if tag is not None:
            require(tag.get("object", {}).get("type") == "commit" and tag["object"].get("sha") == ANCHOR, "existing evidence tag has a different target or tag type")
        return release, record["origin_workflow"]
    require(tag is None, "existing tag has no matching owned draft; refusing to reuse it")
    record = {"schema_version": 1, "archive_plan_sha256": plan_sha, "release_anchor_commit": ANCHOR,
              "runtime_source_commit": RUNTIME, "auxiliary_execution_commit": AUXILIARY, "origin_workflow": context}
    release = api.json("POST", base + "/releases", body={
        "tag_name": TAG, "target_commitish": ANCHOR, "name": TITLE,
        "body": BODY_PREFIX + canonical(record).decode("utf-8").rstrip("\n") + BODY_SUFFIX,
        "draft": True, "prerelease": True, "make_latest": "false", "generate_release_notes": False,
    })
    require(release.get("draft") is True and release.get("prerelease") is True and release.get("tag_name") == TAG and release.get("target_commitish") == ANCHOR, "created release differs from the requested unpublished draft")
    return release, context


def ensure_asset(api, release_id, name, path, work):
    expected_sha = file_digest(path)
    expected_size = Path(path).stat().st_size
    base = "/repos/" + REPOSITORY
    matches = [row for row in api.listing(base + "/releases/" + str(release_id) + "/assets") if row.get("name") == name]
    require(len(matches) <= 1, "duplicate release asset names")
    asset = matches[0] if matches else api.upload(release_id, name, path)
    require(asset.get("name") == name and asset.get("state") == "uploaded" and asset.get("size") == expected_size, "asset metadata mismatch; no replacement permitted")
    if asset.get("digest") is not None:
        require(asset["digest"] == "sha256:" + expected_sha, "existing or uploaded asset digest mismatch; no replacement permitted")
    require(positive_integer(asset.get("id")), "missing release asset ID")
    check = Path(work) / ("asset-check-" + str(asset["id"]))
    api.download(base + "/releases/assets/" + str(asset["id"]), check, expected_size)
    require(file_digest(check) == expected_sha, "release asset re-download SHA256 mismatch")
    check.unlink()
    # Store the re-downloaded identity, which is stable when an identical transfer
    # resumes; a temporarily absent server digest must not change manifest bytes.
    return {"asset_id": asset["id"], "name": name, "bytes": expected_size, "sha256": expected_sha,
            "download_verified": True,
            "api_url": "https://api.github.com" + base + "/releases/assets/" + str(asset["id"])}


def write_json(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def transfer(args):
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    context = workflow_context()
    plan = inventory_plan(args.inventory, args.inventory_sha256)
    plan_sha = digest(canonical(plan))
    write_json(output / "archive-plan.json", plan)
    receipt = {"schema_version": 1, "status": "incomplete", "archive_plan_sha256": plan_sha,
               "workflow": context, "release": None, "verified_assets": [], "published": False}
    write_json(output / "archive-receipt.json", receipt)
    api = GitHub(os.environ.get("GITHUB_TOKEN"))
    observations = verify_api_sources(api, plan)
    write_json(output / "api-observations.json", observations)
    with tempfile.TemporaryDirectory(prefix="losat-evidence-archive-") as temporary:
        work = Path(temporary)
        downloaded = {}
        manifest_lines = ["path\tbytes\tsha256\n"]
        # All seven archives are fully checked before any release is created or changed.
        for source in plan["sources"]:
            path = work / source["asset_name"]
            api.download("/repos/" + REPOSITORY + "/actions/artifacts/" + str(source["artifact_id"]) + "/zip", path, source["zip_bytes"])
            members = verify_zip(path, source)
            downloaded[source["asset_name"]] = path
            for item in members:
                manifest_lines.append(source["asset_name"] + "/" + item["path"] + "\t" + str(item["bytes"]) + "\t" + item["sha256"] + "\n")
            print("Verified source artifact " + str(source["artifact_id"]) + " (" + source["role"] + ")", flush=True)
        manifest_path = output / "MANIFEST.tsv"
        manifest_path.write_text(manifest_lines[0] + "".join(sorted(manifest_lines[1:])), encoding="utf-8")
        release, origin = draft_release(api, plan_sha, context)
        release_id = release["id"]
        require(positive_integer(release_id), "invalid draft release ID")
        release_record = {"release_id": release_id, "tag": TAG, "anchor_commit": ANCHOR,
                          "draft": True, "prerelease": True, "published": False,
                          "api_url": "https://api.github.com/repos/" + REPOSITORY + "/releases/" + str(release_id),
                          "html_url": release.get("html_url")}
        receipt["release"] = release_record
        write_json(output / "archive-receipt.json", receipt)
        allowed_assets = set(downloaded) | {"MANIFEST.tsv", "artifact-manifest.json"}
        existing = api.listing("/repos/" + REPOSITORY + "/releases/" + str(release_id) + "/assets")
        require(all(item.get("name") in allowed_assets for item in existing), "owned draft contains an unexpected asset; refusing to change it")
        for source in plan["sources"]:
            asset = ensure_asset(api, release_id, source["asset_name"], downloaded[source["asset_name"]], work)
            receipt["verified_assets"].append(asset)
            write_json(output / "archive-receipt.json", receipt)
        source_assets = list(receipt["verified_assets"])
        manifest_asset = ensure_asset(api, release_id, "MANIFEST.tsv", manifest_path, work)
        receipt["verified_assets"].append(manifest_asset)
        write_json(output / "archive-receipt.json", receipt)
        artifact_manifest = {
            "schema_version": 1, "archive_plan_sha256": plan_sha, "plan": plan,
            "release": release_record, "origin_archive_workflow": origin,
            "observed_source_api": observations, "source_assets": source_assets,
            "member_manifest": {**manifest_asset, "path_namespace": "release_asset_name/relative_path_inside_zip",
                                "file_count": sum(item["file_count"] for item in plan["sources"]),
                                "uncompressed_bytes": sum(item["uncompressed_bytes"] for item in plan["sources"])},
        }
        artifact_path = output / "artifact-manifest.json"
        write_json(artifact_path, artifact_manifest)
        receipt["verified_assets"].append(ensure_asset(api, release_id, "artifact-manifest.json", artifact_path, work))
        final_release = api.json("GET", "/repos/" + REPOSITORY + "/releases/" + str(release_id))
        require(final_release.get("draft") is True and final_release.get("prerelease") is True and final_release.get("tag_name") == TAG and final_release.get("target_commitish") == ANCHOR and final_release.get("body") == release.get("body") and final_release.get("name") == TITLE, "release no longer matches the owned unpublished draft")
        final_assets = api.listing("/repos/" + REPOSITORY + "/releases/" + str(release_id) + "/assets")
        require(len(final_assets) == 9 and {item.get("name") for item in final_assets} == allowed_assets, "final release asset set differs from the nine-item plan")
        verified = {item["name"]: item for item in receipt["verified_assets"]}
        for item in final_assets:
            expected = verified[item["name"]]
            require(item.get("id") == expected["asset_id"] and item.get("size") == expected["bytes"] and item.get("state") == "uploaded", "verified asset identity changed before completion")
            require(item.get("digest") in (None, "sha256:" + expected["sha256"]), "verified asset digest changed before completion")
        receipt["status"] = "pass"
        receipt["origin_archive_workflow"] = origin
        write_json(output / "archive-receipt.json", receipt)
        lines = ["# Integrated LOSAT research evidence\n", "\nThis release remains an unpublished draft; it is not a software release.\n",
                 "\nRelease: " + str(release_record["html_url"]) + "\n",
                 "\nRelease ID: " + str(release_id) + "; tag: `" + TAG + "`.\n",
                 "\nThe release anchor is default-branch commit `" + ANCHOR + "`; it is not the measured runtime.\n",
                 "Runtime source: `" + RUNTIME + "`. Auxiliary execution: `" + AUXILIARY + "`.\n",
                 "\n`MANIFEST.tsv` lists every regular ZIP member as `asset-name.zip/member-path`, bytes, and SHA256.\n",
                 "`artifact-manifest.json` binds these members to the original Actions IDs, runs, heads, job conclusions, and verified release assets.\n",
                 "Initial failed auxiliary gates are preserved as failed evidence. No archive member was extracted or executed.\n",
                 "\n| Asset | ZIP bytes | Files | Uncompressed bytes | SHA256 |\n|---|---:|---:|---:|---|\n"]
        for source in plan["sources"]:
            lines.append("| " + source["asset_name"] + " | " + str(source["zip_bytes"]) + " | " + str(source["file_count"]) + " | " + str(source["uncompressed_bytes"]) + " | " + source["zip_sha256"] + " |\n")
        (output / "README.md").write_text("".join(lines), encoding="utf-8")
    print("Evidence copied and all nine assets re-downloaded successfully; draft remains unpublished.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--inventory-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        transfer(args)
    except Exception as error:
        args.output.mkdir(parents=True, exist_ok=True)
        # All raised network errors are intentionally sanitized above.
        write_json(args.output / "failure.json", {"status": "fail", "error": str(error),
                                                  "published": False, "automatic_cleanup": False,
                                                  "note": "No release, tag, or asset was deleted or overwritten. A partial owned draft may remain."})
        print("Evidence archive failed: " + str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
