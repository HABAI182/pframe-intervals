#!/usr/bin/env python3
r"""Quota-aware stateless `claude -p` runner with automatic 5-hour reset sleep & resume.

Directly inherits AutoMath's proven rate-limit detection, metrics.jsonl 5h rolling window
estimation, and exact reset-time + 90s buffer auto-resume logic.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT / "workspace"
METRICS_FILE = WORKSPACE / "metrics.jsonl"
STATUS_FILE = WORKSPACE / "quota_status.json"

OVERLOADED_SLEEP_SEC = 180      # 3 min backoff for transient API overload (529)
FALLBACK_RATE_LIMIT_SEC = 1800  # 30 min fallback only if reset time & 5h history unavailable
RATE_LIMIT_BUFFER_SEC = 90      # Extra 90s safety margin after exact reset time
AUTH_ERROR_SLEEP_SEC = 300      # 5 min pause on transient auth issue


def log(msg: str) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def emit_zero_token_notice(title: str, body: str, status_payload: dict | None = None) -> None:
    """0-token automatic feedback: write workspace/quota_status.json and show a non-blocking Windows toast."""
    WORKSPACE.mkdir(parents=True, exist_ok=True)
    if status_payload is not None:
        status_payload = dict(status_payload)
        status_payload["updated_local"] = datetime.now().isoformat(timespec="seconds")
        try:
            STATUS_FILE.write_text(json.dumps(status_payload, indent=2, ensure_ascii=False), encoding="utf-8")
        except Exception:
            pass
    if os.name == "nt":
        safe_title = title.replace("'", "''")
        safe_body = body.replace("'", "''")
        ps = (
            "Add-Type -AssemblyName System.Windows.Forms; "
            "$n = New-Object System.Windows.Forms.NotifyIcon; "
            "$n.Icon = [System.Drawing.SystemIcons]::Information; "
            "$n.Visible = $true; "
            f"$n.ShowBalloonTip(8000, '{safe_title}', '{safe_body}', [System.Windows.Forms.ToolTipIcon]::Info); "
            "Start-Sleep -Seconds 9; $n.Dispose()"
        )
        try:
            subprocess.Popen(
                ["powershell", "-NoProfile", "-WindowStyle", "Hidden", "-Command", ps],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except Exception:
            pass


def _kill_process_tree(pid: int) -> None:
    if os.name == "nt":
        try:
            subprocess.run(
                ["taskkill", "/F", "/T", "/PID", str(pid)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=15,
            )
        except Exception:
            pass


def ensure_tool_paths() -> None:
    extra = [
        Path.home() / ".elan" / "bin",
        Path.home() / ".local" / "bin",
        Path(os.environ.get("APPDATA", "")) / "npm" if os.environ.get("APPDATA") else None,
        Path(r"D:\python"),
    ]
    current = os.environ.get("PATH", "")
    parts = current.split(os.pathsep) if current else []
    for p in extra:
        if p and p.is_dir() and str(p) not in parts:
            parts.insert(0, str(p))
    os.environ["PATH"] = os.pathsep.join(parts)
    os.environ["PYTHONUTF8"] = "1"
    os.environ["LANG"] = "en_US.UTF-8"
    os.environ["LC_ALL"] = "en_US.UTF-8"


def record_metric(entry: dict) -> None:
    WORKSPACE.mkdir(parents=True, exist_ok=True)
    entry["ts"] = datetime.now().isoformat(timespec="seconds")
    with METRICS_FILE.open("a", encoding="utf-8") as f:
        f.write(json.dumps(entry, ensure_ascii=False) + "\n")


def estimate_5h_window_reset_sec(now: datetime | None = None) -> int | None:
    if not METRICS_FILE.exists():
        return None
    now = now or datetime.now()
    cutoff = now - timedelta(hours=5)
    earliest: datetime | None = None
    for ln in METRICS_FILE.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        try:
            row = json.loads(ln)
            if row.get("status") not in {"OK", "MAX_TURNS", "TIMEOUT"}:
                continue
            ts = datetime.fromisoformat(row["ts"])
            if cutoff <= ts <= now and (earliest is None or ts < earliest):
                earliest = ts
        except Exception:
            continue
    if earliest is None:
        return None
    reset_at = earliest + timedelta(hours=5)
    delta = int((reset_at - now).total_seconds()) + RATE_LIMIT_BUFFER_SEC
    return max(120, min(delta, 5 * 3600 + 300))


def compute_rate_limit_sleep_sec(raw_output: str, now: datetime | None = None) -> tuple[int, str]:
    now = now or datetime.now()
    lower = (raw_output or "").lower()

    if "overloaded" in lower and not any(k in lower for k in ["usage limit", "hit your limit", "resets", "rate limit"]):
        return OVERLOADED_SLEEP_SEC, "transient API overload (3m backoff)"

    m_hm = re.search(r"(?:resets?|try again|retry)\s+(?:in|after)\s+(\d+)\s*h(?:ours?)?(?:\s*(\d+)\s*m(?:in(?:ute)?s?)?)?", lower)
    if m_hm:
        hrs, mins = int(m_hm.group(1)), int(m_hm.group(2) or 0)
        sec = hrs * 3600 + mins * 60 + RATE_LIMIT_BUFFER_SEC
        return min(sec, 24 * 3600), f"parsed relative reset ({hrs}h {mins}m + {RATE_LIMIT_BUFFER_SEC}s buffer)"

    m_min = re.search(r"(?:resets?|try again|retry)\s+(?:in|after)\s+(\d+)\s*m(?:in(?:ute)?s?)?\b", lower)
    if m_min:
        mins = int(m_min.group(1))
        sec = mins * 60 + RATE_LIMIT_BUFFER_SEC
        return min(sec, 24 * 3600), f"parsed relative reset ({mins}m + {RATE_LIMIT_BUFFER_SEC}s buffer)"

    m_sec = re.search(r"(?:retry[- ]?after|resets?\s+in)\s*:?\s*(\d+)\s*(?:s|sec|seconds)?\b", lower)
    if m_sec and int(m_sec.group(1)) >= 30:
        s_val = int(m_sec.group(1))
        return min(s_val + RATE_LIMIT_BUFFER_SEC, 24 * 3600), f"parsed retry-after ({s_val}s + buffer)"

    m_ampm = re.search(r"(?:resets?|available|try again)\s*(?:at\s*)?(\d{1,2})(?::(\d{2}))?\s*(am|pm)\b", lower)
    if m_ampm:
        h, minute, ampm = int(m_ampm.group(1)), int(m_ampm.group(2) or 0), m_ampm.group(3)
        if ampm == "pm" and h != 12:
            h += 12
        elif ampm == "am" and h == 12:
            h = 0
        if 0 <= h <= 23 and 0 <= minute <= 59:
            target = now.replace(hour=h, minute=minute, second=0, microsecond=0)
            if target <= now:
                target += timedelta(days=1)
            sec = int((target - now).total_seconds()) + RATE_LIMIT_BUFFER_SEC
            return min(sec, 24 * 3600), f"parsed exact reset clock ({target.strftime('%Y-%m-%d %H:%M')} + {RATE_LIMIT_BUFFER_SEC}s)"

    m_24 = re.search(r"(?:resets?|available|try again)\s*(?:at\s*)?(\d{1,2}):(\d{2})\b", lower)
    if m_24:
        h, minute = int(m_24.group(1)), int(m_24.group(2))
        if 0 <= h <= 23 and 0 <= minute <= 59:
            target = now.replace(hour=h, minute=minute, second=0, microsecond=0)
            if target <= now:
                target += timedelta(days=1)
            sec = int((target - now).total_seconds()) + RATE_LIMIT_BUFFER_SEC
            return min(sec, 24 * 3600), f"parsed 24h reset clock ({target.strftime('%Y-%m-%d %H:%M')} + {RATE_LIMIT_BUFFER_SEC}s)"

    est = estimate_5h_window_reset_sec(now)
    if est is not None:
        wake = now + timedelta(seconds=est)
        return est, f"computed from 5h rolling window in metrics.jsonl (resume ~{wake.strftime('%H:%M:%S')})"

    return FALLBACK_RATE_LIMIT_SEC, "fallback 30m backoff"


def extract_model_routing(payload: dict, requested_model: str) -> dict:
    """Extract actual billed/canonical model(s) from claude -p JSON output and detect silent downgrades."""
    mu = payload.get("modelUsage")
    actual_models: list[str] = []
    canonical_models: list[str] = []
    if isinstance(mu, dict):
        actual_models = sorted(str(k) for k in mu.keys())
        canon_set = {
            str(v.get("canonicalModel"))
            for v in mu.values()
            if isinstance(v, dict) and v.get("canonicalModel")
        }
        canonical_models = sorted(canon_set)
    observed = sorted(set(actual_models) | set(canonical_models))
    req_norm = (requested_model or "").strip().lower()
    downgraded = False
    if req_norm and observed:
        if req_norm in {"opus", "sonnet", "haiku"}:
            downgraded = any(req_norm not in m.lower() for m in observed)
        else:
            downgraded = any(m.lower() != req_norm for m in observed)
    return {
        "requested_model": requested_model,
        "actual_models": actual_models,
        "canonical_models": canonical_models,
        "model_downgraded": downgraded,
    }


def is_rate_limited(combined: str, payload: dict) -> bool:
    lower = (combined or "").lower()
    result_str = str(payload.get("result", "")).lower()
    text = f"{lower}\n{result_str}"
    markers = [
        "rate limit",
        "usage limit",
        "hit your limit",
        "limit reached",
        "out of extra usage",
        "overloaded",
        "429",
        "529",
        "too many requests",
        "resets ",
    ]
    return any(m in text for m in markers)


def run_with_quota_wait(args: argparse.Namespace) -> int:
    ensure_tool_paths()
    claude_bin = shutil.which("claude")
    if not claude_bin:
        log("ERROR: claude CLI not found in PATH")
        return 2

    prompt_text = Path(args.prompt).read_text(encoding="utf-8")
    log_dir = WORKSPACE / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    attempt = 0
    while attempt < args.max_retries:
        attempt += 1
        cmd = [
            claude_bin,
            "-p",
            "--model", args.model,
            "--effort", args.effort,
            "--max-turns", str(args.max_turns),
            "--output-format", "json",
            "--strict-mcp-config",
            "--permission-mode", "dontAsk",
            "--allowedTools", args.allowed_tools,
        ]
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        log_file = log_dir / f"{stamp}_{args.phase}_try{attempt}.log"
        log(f"[try {attempt}] Launching claude -p (model={args.model}, effort={args.effort}, max_turns={args.max_turns}) in {ROOT}")
        if attempt > 1:
            emit_zero_token_notice(
                f"AutoMath: {args.phase} 已自动恢复",
                f"Claude 额度已重置，正在重启第 {attempt} 次运行 ({args.model}/{args.effort})",
                {"state": "RESUMED", "phase": args.phase, "attempt": attempt, "model": args.model},
            )
        else:
            emit_zero_token_notice(
                f"AutoMath: 启动 {args.phase}",
                f"Claude ({args.model}/{args.effort}) 已启动",
                {"state": "RUNNING", "phase": args.phase, "attempt": attempt, "model": args.model},
            )
        t0 = time.monotonic()
        proc = subprocess.Popen(
            cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            cwd=str(ROOT),
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        try:
            stdout_txt, stderr_txt = proc.communicate(input=prompt_text, timeout=args.timeout)
        except subprocess.TimeoutExpired:
            _kill_process_tree(proc.pid)
            try:
                stdout_txt, stderr_txt = proc.communicate(timeout=10)
            except Exception:
                stdout_txt, stderr_txt = "", ""
            log_file.write_text(f"TIMEOUT after {args.timeout}s\nSTDOUT:\n{stdout_txt}\nSTDERR:\n{stderr_txt}", encoding="utf-8")
            record_metric({"phase": args.phase, "model": args.model, "effort": args.effort, "status": "TIMEOUT"})
            log(f"TIMEOUT after {args.timeout}s -> {log_file}")
            emit_zero_token_notice(
                f"AutoMath: {args.phase} 超时停止",
                f"已超过 {args.timeout}s 并自动清理子进程树，日志已保存",
                {"state": "TIMEOUT", "phase": args.phase, "log_file": str(log_file)},
            )
            return 124

        elapsed = round(time.monotonic() - t0, 1)
        combined = f"{stdout_txt}\n---STDERR---\n{stderr_txt}"
        log_file.write_text(combined, encoding="utf-8")

        payload = {}
        try:
            payload = json.loads(stdout_txt)
        except Exception:
            pass

        routing = extract_model_routing(payload, args.model)
        if routing["model_downgraded"]:
            log(
                f"MODEL_DOWNGRADE_WARNING: requested={routing['requested_model']} "
                f"actual={routing['actual_models']} canonical={routing['canonical_models']} "
                f"(phase={args.phase}, log={log_file})"
            )
            emit_zero_token_notice(
                "AutoMath: 模型降级告警",
                f"{args.phase} 请求 {routing['requested_model']} 实际返回 {routing['canonical_models'] or routing['actual_models']}",
                {"state": "MODEL_DOWNGRADE", "phase": args.phase, **routing, "log_file": str(log_file)},
            )

        is_err = bool(payload.get("is_error")) or proc.returncode != 0
        if is_err and is_rate_limited(combined, payload):
            sleep_sec, reason = compute_rate_limit_sleep_sec(f"{payload.get('result', '')}\n{combined}")
            wake_dt = datetime.now() + timedelta(seconds=sleep_sec)
            wake_at = wake_dt.strftime("%Y-%m-%d %H:%M:%S")
            wake_utc = datetime.now(timezone.utc) + timedelta(seconds=sleep_sec)
            wake_beijing = (wake_utc + timedelta(hours=8)).strftime("%Y-%m-%d %H:%M:%S UTC+8")
            record_metric({
                "phase": args.phase,
                "model": args.model,
                "actual_models": routing["actual_models"],
                "canonical_models": routing["canonical_models"],
                "model_downgraded": routing["model_downgraded"],
                "effort": args.effort,
                "status": "RATE_LIMIT",
                "sleep_sec": sleep_sec,
                "wake_at": wake_at,
                "wake_beijing": wake_beijing,
                "reason": reason,
            })
            rl_payload = {
                "state": "RATE_LIMIT",
                "phase": args.phase,
                "sleep_sec": sleep_sec,
                "wake_at_local": wake_at,
                "wake_at_beijing": wake_beijing,
                "reason": reason,
                **routing,
                "log_file": str(log_file),
            }
            emit_zero_token_notice(
                "AutoMath: Claude 额度触顶",
                f"{args.phase} 预计 {wake_beijing} 重置 ({sleep_sec // 60}m)",
                rl_payload,
            )
            if args.exit_on_rate_limit:
                log(f"RATE_LIMIT detected ({reason}). Exiting with code 42 for 0-token Antigravity schedule wakeup at {wake_beijing}.")
                print(json.dumps(rl_payload, indent=2, ensure_ascii=False), flush=True)
                return 42
            log(f"RATE_LIMIT detected ({reason}). Sleeping {sleep_sec}s until ~{wake_at} ({wake_beijing}), then auto-resuming...")
            time.sleep(sleep_sec)
            continue

        status = "OK" if not is_err else "ERROR"
        if payload.get("subtype") == "error_max_turns":
            status = "MAX_TURNS"
        record_metric({
            "phase": args.phase,
            "model": args.model,
            "actual_models": routing["actual_models"],
            "canonical_models": routing["canonical_models"],
            "model_downgraded": routing["model_downgraded"],
            "effort": args.effort,
            "status": status,
            "elapsed_sec": elapsed,
            "num_turns": payload.get("num_turns"),
            "total_cost_usd": payload.get("total_cost_usd"),
            "rc": proc.returncode,
        })

        summary = {
            "status": status,
            "rc": proc.returncode,
            "elapsed_sec": elapsed,
            "num_turns": payload.get("num_turns"),
            "total_cost_usd": payload.get("total_cost_usd"),
            **routing,
            "log_file": str(log_file),
            "result_preview": str(payload.get("result", combined))[:1200],
        }
        emit_zero_token_notice(
            f"AutoMath: {args.phase} 结束 ({status})",
            f"耗时 {elapsed}s, turns={payload.get('num_turns')}, cost=${payload.get('total_cost_usd')}",
            {"state": status, "phase": args.phase, "elapsed_sec": elapsed, "log_file": str(log_file)},
        )
        print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)
        return proc.returncode

    log("ERROR: Exceeded max_retries waiting for quota.")
    return 3


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prompt", required=True)
    ap.add_argument("--phase", default="step")
    ap.add_argument("--model", default="opus")
    ap.add_argument("--effort", default="high")
    ap.add_argument("--max-turns", type=int, default=45)
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--max-retries", type=int, default=12)
    ap.add_argument("--allowed-tools", default="Read,Write,Edit,Bash,PowerShell,Glob,Grep")
    ap.add_argument(
        "--exit-on-rate-limit",
        action="store_true",
        help="Exit immediately with code 42 + JSON on RATE_LIMIT so Antigravity wakes up with 0 polling and uses native schedule().",
    )
    return run_with_quota_wait(ap.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
