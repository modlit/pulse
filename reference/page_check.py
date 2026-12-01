"""Checks the pulse page in headless Chromium against a local server of public/.

Run: nice uv run --with playwright python reference/page_check.py [screenshot dir]
"""
import http.server
import socketserver
import sys
import threading
from functools import partial
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[3]
PUBLIC = ROOT / "public"
FIX = ROOT / "apps" / "pulse" / "src" / "fixtures" / "parse"
SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
PORT = 4193
FAILS = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg, flush=True)
    if not cond:
        FAILS.append(msg)


def serve():
    handler = partial(http.server.SimpleHTTPRequestHandler, directory=str(PUBLIC))
    handler.log_message = lambda *a: None
    socketserver.TCPServer.allow_reuse_address = True
    httpd = socketserver.ThreadingTCPServer(("127.0.0.1", PORT), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd


def cell(pg, row, col):
    return pg.inner_text(f"#c-{row}-{col}").strip()


def num(s):
    try:
        return float(s.replace(",", "").split()[0])
    except (ValueError, IndexError):
        return float("nan")


def wait_analysed(pg, gen):
    pg.wait_for_function(f"window.__pulse && __pulse.analysed >= {gen} && !__pulse.busy", timeout=60_000)


def settle(pg):
    pg.wait_for_timeout(300)
    pg.wait_for_function("!__pulse.busy", timeout=60_000)


def click_and_wait(pg, sel):
    g = pg.evaluate("__pulse.analysed")
    pg.click(sel)
    wait_analysed(pg, g + 1)


# The numbers the write-up quotes for the "Try it" steps (src/content/projects/pulse.md):
# page figures, from the detected beats the buttons act on.
STORY = {
    "f1o01": {"clean_auto": 14.76, "clean_auto_note": "flagged 2 ectopic, 1 short, 2 long and changed 7 intervals",
              "inj": 98.09, "inj_hfpk": 0.215, "inj_auto": 14.11, "inj_auto_hfpk": 0.250},
    "f1y01": {"clean_auto": 81.04, "clean_auto_note": "flagged 2 missed, 4 long and changed 8 intervals",
              "inj": 131.94, "inj_hfpk": 0.316, "inj_auto": 82.77, "inj_auto_hfpk": 0.160,
              "lfhf": 0.313, "inj_auto_lfhf": 0.456},
}


def story(pg, key, width):
    """Auto on the clean beats, then inject, then auto: the write-up's numbers."""
    w = STORY[key]
    pg.click("#auto")
    pg.wait_for_function("__pulse.results.auto", timeout=30_000)
    v = num(cell(pg, "rmssd", "auto"))
    check(abs(v - w["clean_auto"]) < 0.006, f"[{width}] {key} auto on clean beats RMSSD {v} = {w['clean_auto']}")
    note = pg.inner_text("#autonote")
    check(w["clean_auto_note"] in note, f"[{width}] {key} clean auto note: {note}")
    if "lfhf" in w:
        v = num(cell(pg, "lfhf", "raw"))
        check(abs(v - w["lfhf"]) < 0.006, f"[{width}] {key} clean LF/HF {v} = {w['lfhf']}")
    click_and_wait(pg, "#reset")
    click_and_wait(pg, "#inject")
    v, pk = num(cell(pg, "rmssd", "raw")), num(cell(pg, "hfpk", "raw"))
    check(abs(v - w["inj"]) < 0.006, f"[{width}] {key} injected RMSSD {v} = {w['inj']}")
    check(abs(pk - w["inj_hfpk"]) < 0.0006, f"[{width}] {key} injected HF peak {pk} = {w['inj_hfpk']}")
    check(cell(pg, "rmssd", "auto") in ("–", ""), f"[{width}] {key} auto column empty until asked")
    pg.click("#auto")
    pg.wait_for_function("__pulse.results.auto", timeout=30_000)
    v, pk = num(cell(pg, "rmssd", "auto")), num(cell(pg, "hfpk", "auto"))
    check(abs(v - w["inj_auto"]) < 0.006, f"[{width}] {key} injected then auto RMSSD {v} = {w['inj_auto']}")
    check(abs(pk - w["inj_auto_hfpk"]) < 0.0006, f"[{width}] {key} injected then auto HF peak {pk} = {w['inj_auto_hfpk']}")
    if "inj_auto_lfhf" in w:
        v = num(cell(pg, "lfhf", "auto"))
        check(abs(v - w["inj_auto_lfhf"]) < 0.006, f"[{width}] {key} injected then auto LF/HF {v} = {w['inj_auto_lfhf']}")
    check("changed" in pg.inner_text("#autonote"), f"[{width}] {key} auto note: {pg.inner_text('#autonote')}")
    click_and_wait(pg, "#reset")


def main():
    httpd = serve()
    url = f"http://127.0.0.1:{PORT}/pulse/?test=1"
    with sync_playwright() as p:
        b = p.chromium.launch()
        for width in (1400, 390):
            pg = b.new_page(viewport={"width": width, "height": 900})
            errors = []
            pg.on("pageerror", lambda e: errors.append(str(e)))
            pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
            pg.goto(url)
            pg.wait_for_function("document.getElementById('status').textContent.startsWith('Analysed')", timeout=60_000)
            wait_analysed(pg, 1)
            check(True, f"[{width}] older heart loaded: {pg.inner_text('#status')}")
            raw, ann = num(cell(pg, "rmssd", "raw")), num(cell(pg, "rmssd", "ann"))
            check(abs(raw - 15.70) < 0.006, f"[{width}] older heart RMSSD from detected beats {raw} ~ 15.70")
            check(abs(ann - 15.57) < 0.006, f"[{width}] older heart annotated RMSSD {ann} = 15.57")
            if SHOTS:
                pg.screenshot(path=str(SHOTS / f"older_{width}.png"), full_page=True)

            # Inject and Auto-correct in the same tick: the auto reply must not be applied to
            # the beats from before injection.
            pg.evaluate("document.getElementById('inject').click(); document.getElementById('auto').click()")
            settle(pg)
            raw, auto = num(cell(pg, "rmssd", "raw")), cell(pg, "rmssd", "auto")
            check(abs(raw - STORY["f1o01"]["inj"]) < 0.006, f"[{width}] inject+auto race: raw RMSSD {raw} is the injected one")
            check(auto in ("–", "") or abs(num(auto) - STORY["f1o01"]["inj_auto"]) < 0.006,
                  f"[{width}] inject+auto race: auto RMSSD {auto} is empty or from the injected beats")
            click_and_wait(pg, "#reset")
            # An inject reply that arrives after a new window has loaded must be dropped.
            pg.evaluate("document.getElementById('inject').click(); document.getElementById('reset').click()")
            settle(pg)
            check(pg.evaluate("__pulse.injected.length") == 0 and abs(num(cell(pg, "rmssd", "raw")) - 15.70) < 0.006,
                  f"[{width}] inject then reset: raw RMSSD {cell(pg, 'rmssd', 'raw')} is the clean one")

            # Young heart.
            g = pg.evaluate("__pulse.analysed")
            pg.click("#demo-f1y01")
            pg.wait_for_function("__pulse.demo === 'f1y01'", timeout=30_000)
            wait_analysed(pg, g + 1)
            raw, ann = num(cell(pg, "rmssd", "raw")), num(cell(pg, "rmssd", "ann"))
            check(abs(raw - 96.33) < 0.1, f"[{width}] young heart RMSSD from detected beats {raw} ~ 96.3")
            check(abs(ann - 96.11) < 0.006, f"[{width}] young heart annotated RMSSD {ann} = 96.11")
            hf = pg.inner_text("#hf-label")
            br = pg.inner_text("#resp-label")
            check("0.316 Hz" in hf and "19.0 breaths/min" in hf, f"[{width}] HF peak label: {hf}")
            check("0.317 Hz" in br, f"[{width}] breathing marker: {br}")
            if SHOTS:
                pg.screenshot(path=str(SHOTS / f"young_{width}.png"), full_page=True)
            story(pg, "f1y01", width)

            # Older heart: inject, then auto-correct.
            g = pg.evaluate("__pulse.analysed")
            pg.click("#demo-f1o01")
            pg.wait_for_function("__pulse.demo === 'f1o01'", timeout=30_000)
            wait_analysed(pg, g + 1)
            story(pg, "f1o01", width)
            click_and_wait(pg, "#inject")
            hand = num(cell(pg, "rmssd", "hand"))
            check(abs(hand - STORY["f1o01"]["inj"]) < 0.006, f"[{width}] injected hand-checked RMSSD {hand}")

            # Click the Poincare point with the largest successive difference.
            i = pg.evaluate("(() => { const r = __pulse.results.hand.rr; let b = 0, k = 0; for (let j = 0; j + 1 < r.length; j++) { const d = Math.abs(r[j + 1] - r[j]); if (d > b) { b = d; k = j; } } return k; })()")
            xy = pg.evaluate(f"__pulse.poincarePoint({i})")
            pg.locator("#poincare").scroll_into_view_if_needed()
            xy = pg.evaluate(f"__pulse.poincarePoint({i})")
            pg.mouse.click(xy[0], xy[1])
            pg.wait_for_function("__pulse.selected !== null", timeout=10_000)
            sel = pg.evaluate("__pulse.selected")
            inj = pg.evaluate("__pulse.injected")
            check(sel in inj, f"[{width}] Poincare click selects beat {sel}, an injected one ({inj})")
            t = pg.evaluate(f"__pulse.beats[{sel}]")
            view = pg.evaluate("__pulse.view")
            check(view[0] <= t <= view[1], f"[{width}] trace scrolled to {t:.0f} ms ({view[0]:.0f}-{view[1]:.0f})")

            # Reject it, then undo: metrics come back exactly.
            before = pg.evaluate("Array.from(__pulse.results.hand.metrics)")
            g = pg.evaluate("__pulse.analysed")
            pg.click("#reject-sel")
            wait_analysed(pg, g + 1)
            mid = pg.evaluate("Array.from(__pulse.results.hand.metrics)")
            check(mid[0] == before[0] - 1, f"[{width}] reject removes one beat ({before[0]} -> {mid[0]})")
            g = pg.evaluate("__pulse.analysed")
            pg.click("#undo")
            wait_analysed(pg, g + 1)
            after = pg.evaluate("Array.from(__pulse.results.hand.metrics)")
            same = all((a == b) or (a != a and b != b) for a, b in zip(before, after))
            check(same, f"[{width}] undo restores the exact metrics")

            # A user file: analysed, and no request leaves the page afterwards.
            requests = []
            pg.on("request", lambda r: requests.append(r.url))
            g = pg.evaluate("__pulse.analysed")
            pg.set_input_files("#file", str(FIX / "polar_h10.txt"))
            wait_analysed(pg, g + 1)
            check(pg.inner_text("#status").startswith("Analysed"), f"[{width}] polar_h10.txt: {pg.inner_text('#status')}")
            check(num(cell(pg, "n", "raw")) == 17, f"[{width}] polar_h10.txt: 16 intervals, 17 beats ({cell(pg, 'n', 'raw')})")
            pg.wait_for_timeout(300)
            check(requests == [], f"[{width}] no network request after the file drop ({requests})")
            check("needs" in cell(pg, "lf", "hand"), f"[{width}] short file LF says {cell(pg, 'lf', 'hand')}")

            for name, msg in [("bpm_only.csv", "looks like heart rate in bpm"), ("empty.txt", "no numeric column found")]:
                pg.set_input_files("#file", str(FIX / name))
                pg.wait_for_function(f"document.getElementById('status').textContent.toLowerCase().includes({msg!r})", timeout=10_000)
                check(True, f"[{width}] {name}: {pg.inner_text('#status')}")
            check(requests == [], f"[{width}] still no network request ({requests})")

            # systole's rr.txt with the Kubios column.
            g = pg.evaluate("__pulse.analysed")
            pg.click("#demo-rr")
            pg.wait_for_function("__pulse.demo === 'rr'", timeout=30_000)
            wait_analysed(pg, g + 1)
            check(pg.locator("#c-rmssd-kubios").count() == 1 and cell(pg, "rmssd", "kubios").startswith("45.545"),
                  f"[{width}] Kubios column RMSSD {cell(pg, 'rmssd', 'kubios') if pg.locator('#c-rmssd-kubios').count() else 'missing'}")
            note = pg.inner_text("#tablenote")
            check("Kubios" in note and "RMSSD agrees to 0.002 ms" in note, f"[{width}] Kubios gap note shown: {note}")
            kub = pg.inner_text("#c-hf-kubios")
            # Injected artefacts must not be reported as a Kubios settings gap.
            click_and_wait(pg, "#inject")
            check(pg.inner_text("#tablenote") == note, f"[{width}] Kubios note after inject still compares the unmodified file: {pg.inner_text('#tablenote')}")
            check(pg.inner_text("#c-hf-kubios") == kub, f"[{width}] Kubios HF cell after inject {pg.inner_text('#c-hf-kubios')} == {kub}")
            click_and_wait(pg, "#reset")
            check(abs(num(cell(pg, "rmssd", "raw")) - 45.55) < 0.006, f"[{width}] rr.txt RMSSD {cell(pg, 'rmssd', 'raw')}")
            check(cell(pg, "vlf", "raw").find("5 min") >= 0 or pg.locator("#c-vlf-raw.grey").count() == 1, f"[{width}] VLF greyed under 5 min")
            if SHOTS:
                pg.screenshot(path=str(SHOTS / f"rr_{width}.png"), full_page=True)

            overflow = pg.evaluate("document.documentElement.scrollWidth - document.documentElement.clientWidth")
            check(overflow <= 0, f"[{width}] no horizontal scroll ({overflow}px)")
            check(not errors, f"[{width}] no page errors {errors}")
            pg.close()
        b.close()
    httpd.shutdown()
    print("FAILED: " + str(len(FAILS)) if FAILS else "ALL PASSED")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
