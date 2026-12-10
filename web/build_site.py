#!/usr/bin/env python3
"""Inline did_core.py into template.html -> ../docs/index.html (the page served by GitHub Pages).

Usage (from the repository root):  python web/build_site.py [--repo-url URL]
"""
import argparse
import datetime as dt
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-url", default="https://github.com/HarukaKato-omu/smartcity-medical-expenditure-did")
    ap.add_argument("--out", default=str(HERE.parent / "docs" / "index.html"))
    a = ap.parse_args()

    tmpl = (HERE / "template.html").read_text(encoding="utf-8")
    core = (HERE / "did_core.py").read_text(encoding="utf-8")
    if "</script>" in core.lower():
        raise SystemExit("did_core.py must not contain '</script>'")

    html = (tmpl
            .replace("{{DID_CORE}}", core)
            .replace("{{REPO_URL}}", a.repo_url)
            .replace("{{BUILT}}", dt.datetime.now().strftime("%Y-%m-%d %H:%M")))
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"wrote {out} ({len(html.encode('utf-8')):,} bytes)")


if __name__ == "__main__":
    main()
