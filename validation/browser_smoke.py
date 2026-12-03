"""Exercise both the packaged offline viewer and, if supplied, the old HTML."""
import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def run(binary, legacy):
    checks = []
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=binary, args=["--no-sandbox", "--disable-gpu"])
        page = browser.new_page(viewport={"width": 1360, "height": 900})
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        if legacy:
            page.goto(legacy.resolve().as_uri())
            page.wait_for_function("document.querySelector('#stats').textContent.trim().length > 0")
            page.locator('[data-mode="large"]').click()
            page.locator('[data-view="plates"]').click()
            assert page.locator("#map").evaluate("(c) => c.width") > 200
            assert not errors, errors
            checks.append("historical V0.4 offline HTML, large mode and plate layer")
        page.goto((ROOT / "viewer/index.html").as_uri())
        page.wait_for_function("document.querySelector('#status').textContent.includes('42')")
        assert "保留基线" in page.locator("#status").inner_text()
        samples = ROOT / "samples"
        samples.mkdir(exist_ok=True)
        page.locator("#map").screenshot(path=samples / "42-global-baseline.png")
        assert page.locator("#map").evaluate("(c) => c.width") == 512
        checks.append("new offline viewer, default 42 selects V0.17 baseline at width 512")

        page.select_option("#seed", "157")
        assert "迁移通过双分辨率比较" in page.locator("#status").inner_text()
        page.select_option("#resolution", "1024")
        for scale, height in [("medium", 683), ("large", 683), ("huge", 512)]:
            page.select_option("#scale", scale)
            assert page.locator("#map").evaluate("(c) => [c.width,c.height]") == [1024, height]
        checks.append("current seed, sampling widths and all three scales")
        page.select_option("#layer", "crust")
        page.locator("#map").screenshot(path=samples / "157-global-crust.png")
        page.select_option("#layer", "plate")
        assert "汇聚" in page.locator("#legend").inner_text()
        page.locator("#map").screenshot(path=samples / "157-global-plates.png")
        page.select_option("#layer", "terrain")
        page.locator("#overview").click()
        assert page.locator("#scale").input_value() == "medium"
        page.locator("#map").click()
        assert "高程" in page.locator("#inspect").inner_text()
        page.locator("#overview").press("ArrowRight")
        checks.append("overview click and keyboard navigation, pixel inspection, plate and crust layers")

        page.select_option("#seed", "124609")
        page.select_option("#variant", "drift")
        page.select_option("#resolution", "1024")
        titles = page.locator("#cases option").all_text_contents()
        arc = next(i for i, text in enumerate(titles[1:]) if "岛簇" in text)
        page.select_option("#cases", str(arc))
        assert "650 km" in page.locator("#caseInfo").inner_text()
        page.locator("#map").screenshot(path=samples / "124609-medium-arc.png")
        page.select_option("#scale", "large")
        page.locator("#map").screenshot(path=samples / "124609-large-arc-context.png")

        page.select_option("#seed", "524287")
        page.select_option("#variant", "auto")
        page.select_option("#layer", "geology")
        titles = page.locator("#cases option").all_text_contents()
        basin = next(i for i, text in enumerate(titles[1:]) if "盆地" in text)
        page.select_option("#cases", str(basin))
        page.locator("#map").screenshot(path=samples / "524287-medium-basin.png")
        page.set_viewport_size({"width": 390, "height": 844})
        assert page.evaluate("document.documentElement.scrollWidth === innerWidth")
        assert not errors, errors
        checks.append("arc and basin case navigation, experimental override, responsive render and no JS exceptions")
        browser.close()
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary")
    parser.add_argument("--legacy", type=Path)
    args = parser.parse_args()
    checks = run(args.binary, args.legacy)
    print(json.dumps(checks, indent=2))
