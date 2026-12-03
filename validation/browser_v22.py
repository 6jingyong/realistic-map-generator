"""Open the packaged V0.22 viewer and verify both world selection routes."""
import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def check(binary, viewer, seed, adopted, screenshots):
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=binary, args=["--no-sandbox", "--disable-gpu"])
        page = browser.new_page(viewport={"width": 1360, "height": 900})
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto((viewer/"index.html").resolve().as_uri())
        page.select_option("#seed", str(seed))
        page.select_option("#variant", "auto")
        headline = page.locator("#status").inner_text()
        assert ("迁移通过双分辨率比较" if adopted else "双分辨率比较保留基线") in headline
        page.select_option("#resolution", "1024")
        page.select_option("#variant", "old")
        page.select_option("#scale", "huge")
        baseline = page.locator("#map").evaluate("c => c.toDataURL()")
        if screenshots:
            screenshots.mkdir(parents=True, exist_ok=True)
            page.locator("#map").screenshot(path=screenshots/"314159-baseline-global.png")
        page.select_option("#variant", "rifted")
        assert "V0.22 宏观裂谷" in page.locator("#status").inner_text()
        assert page.locator("#map").evaluate("c => c.toDataURL()") != baseline
        if screenshots:
            page.locator("#map").screenshot(path=screenshots/"314159-rifted-global.png")
        for scale, height in [("medium", 683), ("large", 683), ("huge", 512)]:
            page.select_option("#scale", scale)
            assert page.locator("#map").evaluate("c => [c.width,c.height]") == [1024,height]
        page.select_option("#layer", "crust")
        assert "分离陆块" in page.locator("#legend").inner_text()
        options = page.locator("#cases option").all_text_contents()
        case = next(i for i,s in enumerate(options[1:]) if "宏观大陆分裂" in s)
        page.select_option("#cases", str(case))
        assert "接触边 0" in page.locator("#caseInfo").inner_text()
        page.select_option("#scale", "large")
        if screenshots:
            page.screenshot(path=screenshots/"314159-rifted-large-crust.png", full_page=True)
        page.locator("#overview").press("ArrowRight")
        page.locator("#map").click()
        assert "高程" in page.locator("#inspect").inner_text()
        page.set_viewport_size({"width": 390, "height": 844})
        assert page.evaluate("document.documentElement.scrollWidth === innerWidth")
        assert not errors, errors
        return {"seed": seed, "auto": "rifted" if adopted else "old",
                "checks": ["offline file entry", "automatic and explicit variants", "three scales",
                           "distinct baseline and candidate rasters", "macro event jump", "inspection and mobile layout"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary")
    parser.add_argument("--viewer", type=Path, default=ROOT/"viewer")
    parser.add_argument("--seed", type=int, default=314159)
    parser.add_argument("--fallback", action="store_true")
    parser.add_argument("--screenshots", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.binary, args.viewer, args.seed, not args.fallback, args.screenshots), indent=2))
