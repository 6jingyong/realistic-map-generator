"""Exercise the packaged offline V0.23 entry, including regional inheritance."""
import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT=Path(__file__).resolve().parents[1]


def run(binary, viewer, screenshots):
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=binary,args=["--no-sandbox","--disable-gpu"])
        page=browser.new_page(viewport={"width":1440,"height":970})
        errors=[]
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.goto((viewer/"index.html").resolve().as_uri())
        page.wait_for_function("document.querySelector('#status').textContent.includes('314159')",timeout=40000)
        assert "宏观裂谷" in page.locator("#status").inner_text()
        assert page.locator("#map").evaluate("c => [c.width,c.height]")==[512,256]
        for label, season in [("north", "0"), ("south","1")]:
            page.select_option("#layer","rain")
            page.select_option("#season",season)
            image=page.locator("#map").evaluate("c=>c.toDataURL()")
            if label=="north":
                prior=image
            else:
                assert image!=prior
            if screenshots:
                page.locator("#map").screenshot(path=screenshots/f"314159-rain-{label}.png")
        page.select_option("#season","annual")
        page.select_option("#width","1024")
        page.wait_for_function("document.querySelector('#status').textContent.includes('1024 × 512')")
        assert page.locator("#map").evaluate("c => [c.width,c.height]")==[1024,512]
        page.select_option("#layer","current")
        assert "表层流向" in page.locator("#legend").inner_text()
        if screenshots:
            page.locator("#map").screenshot(path=screenshots/"314159-global-currents.png")
        for scale, height in [("medium",683),("large",683),("huge",512)]:
            page.select_option("#scale",scale)
            assert page.locator("#map").evaluate("c=>[c.width,c.height]")==[1024,height]
        cases=page.locator("#cases option").all_text_contents()
        nav=next(i for i,n in enumerate(cases[1:]) if "通航入海候选" in n)
        page.select_option("#cases",str(nav))
        page.select_option("#layer","game")
        assert "通航候选" in page.locator("#inspect").inner_text()
        assert "斯特拉勒河序" in page.locator("#inspect").inner_text()
        same = page.locator("#inspect").inner_text()
        for scale in ("large","huge","medium"):
            page.select_option("#scale",scale)
            assert page.locator("#inspect").inner_text()==same
        page.select_option("#layer","fresh")
        assert "水源候选" in page.locator("#inspect").inner_text()
        assert "常流水源候选" in page.locator("#legend").inner_text()
        page.select_option("#layer","basin")
        assert not page.locator("#outlet").is_disabled()
        page.locator("#outlet").click()
        assert "入海外流" in page.locator("#inspect").inner_text()
        if screenshots:
            page.screenshot(path=screenshots/"314159-medium-watershed.png",full_page=True)
        terminal=next(i for i,n in enumerate(cases[1:]) if "终端湖" in n)
        page.select_option("#cases",str(terminal))
        assert "内流终点" in page.locator("#inspect").inner_text()
        if screenshots:
            page.screenshot(path=screenshots/"314159-medium-terminal-lake.png",full_page=True)
        delta=next(i for i,n in enumerate(cases[1:]) if "三角洲潜势" in n)
        page.select_option("#cases",str(delta))
        page.select_option("#layer","game")
        assert "三角洲潜势" in page.locator("#inspect").inner_text()
        if screenshots:
            page.locator("#map").screenshot(path=screenshots/"314159-medium-delta-potential.png")
        page.select_option("#seed","3761887")
        page.wait_for_function("document.querySelector('#status').textContent.includes('3761887')")
        assert "守门回退" in page.locator("#status").inner_text()
        page.locator("#overview").press("ArrowRight")
        page.locator("#map").click()
        assert "气温" in page.locator("#inspect").inner_text()
        page.set_viewport_size({"width":390,"height":844})
        assert page.evaluate("document.documentElement.scrollWidth===innerWidth")
        assert not errors, errors
        browser.close()
    return {"offline":True,"two_seasons_change_rain":True,"currents":True,"widths":[512,1024],
            "scales":["medium","large","huge"],"navigation_case":True,"terminal_case":True,"delta_case":True,
            "freshwater_candidate_layer":True,"same_inspection_across_crop_scales":True,"baseline_fallback":True,"no_page_errors":True,
            "mobile_no_horizontal_overflow":True}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary")
    p.add_argument("--viewer",type=Path,default=ROOT/"environment-viewer")
    p.add_argument("--screenshots",type=Path)
    a=p.parse_args()
    if a.screenshots:
        a.screenshots.mkdir(parents=True,exist_ok=True)
    print(json.dumps(run(a.binary,a.viewer,a.screenshots),indent=2))
