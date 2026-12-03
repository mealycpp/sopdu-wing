"""Headless check of sim/index.html: serves three.js 0.160 from a local npm copy in place of
cdn.jsdelivr.net (the sandbox blocks that host), takes screenshots, prints console errors.
Usage: python3 sim/shoot.py [/path/to/three/package]"""
import sys, os, asyncio, json
from playwright.async_api import async_playwright
HERE = os.path.dirname(os.path.abspath(__file__))
THREE = sys.argv[1] if len(sys.argv) > 1 else '/tmp/threejs/package'
PFX = 'https://cdn.jsdelivr.net/npm/three@0.160.0/'

async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch(args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'])
        res = {}
        for w, h, theme in [(1280, 900, 'light'), (390, 844, 'light'), (1280, 900, 'dark')]:
            pg = await b.new_page(viewport={'width': w, 'height': h}, color_scheme=theme)
            errs = []
            pg.on('console', lambda m: errs.append(f'{m.type}: {m.text}') if m.type in ('error', 'warning') else None)
            pg.on('pageerror', lambda e: errs.append(f'pageerror: {e}'))
            async def route(r):
                rel = r.request.url[len(PFX):]
                fn = os.path.join(THREE, rel)
                if os.path.exists(fn):
                    await r.fulfill(path=fn, content_type='application/javascript')
                else:
                    await r.fulfill(status=404, body='nf')
            await pg.route(PFX + '**', route)
            await pg.route(lambda u: not u.startswith('file:') and not u.startswith(PFX) and not u.startswith('data:'), lambda r: (errs.append('external request: ' + r.request.url), r.abort()))
            await pg.goto('file://' + os.path.join(HERE, 'index.html') + '#wing-sim')
            await pg.wait_for_timeout(2500)
            await pg.evaluate('window.__sim && (window.__sim.setPlay(false), window.__sim.setPhase(0.25))')
            await pg.wait_for_timeout(400)
            tag = f'{w}_{theme}'
            await pg.screenshot(path=os.path.join(HERE, 'shots', f'sim_{tag}.png'), full_page=True)
            await pg.screenshot(path=os.path.join(HERE, 'shots', f'sim_{tag}_top.png'))
            if w == 1280 and theme == 'light':
                await pg.evaluate("window.__sim.setColor(true); window.__sim.view('tip')")
                await pg.wait_for_timeout(300)
                await pg.locator('.stage').screenshot(path=os.path.join(HERE, 'shots', 'sim_twist_colour.png'))
                d0 = await pg.inner_text('#bLW')
                await pg.click('[data-p=cruiseF]'); await pg.wait_for_timeout(300)
                cf = await pg.inner_text('#bLW')
                await pg.click('[data-p=all1]'); await pg.wait_for_timeout(300)
                a1 = await pg.inner_text('#bLW')
                await pg.click('[data-p=anal]'); await pg.wait_for_timeout(300)
                an = await pg.inner_text('#bLW')
                await pg.click('[data-p=revC]'); await pg.wait_for_timeout(300)
                rc = await pg.inner_text('#bLW')
                res['LW presets'] = dict(default_view=d0, cruise_feather=cf, revC=rc, all1=a1, analysis=an)
            if theme == 'light':   # aero view: arrows + wind + alpha colouring, inset at mid-downstroke
                await pg.evaluate("window.__sim.setAero(true, false); window.__sim.setColor(2); window.__sim.view('iso'); window.__sim.setPlay(true)")
                await pg.wait_for_timeout(1500)
                await pg.evaluate("window.__sim.setPlay(false); window.__sim.setPhase(0.25)")
                await pg.wait_for_timeout(300)
                await pg.locator('.stage').screenshot(path=os.path.join(HERE, 'shots', f'aero_{w}_3d.png'))
                await pg.evaluate("window.__sim.setAero(true, true)"); await pg.wait_for_timeout(200)
                await pg.locator('.stage').screenshot(path=os.path.join(HERE, 'shots', f'aero_{w}_3d_split.png'))
                await pg.locator('.aero').screenshot(path=os.path.join(HERE, 'shots', f'aero_{w}_inset.png'))
                await pg.evaluate("window.__sim.setPhase(0.75)"); await pg.wait_for_timeout(200)
                await pg.locator('.aero').screenshot(path=os.path.join(HERE, 'shots', f'aero_{w}_inset_upstroke.png'))
                await pg.locator('header').screenshot(path=os.path.join(HERE, 'shots', f'header_{w}.png'))
            if theme == 'dark':
                await pg.locator('header').screenshot(path=os.path.join(HERE, 'shots', f'header_{w}_dark.png'))
                await pg.locator('footer').screenshot(path=os.path.join(HERE, 'shots', f'footer_{w}_dark.png'))
            if theme == 'light':   # Bird vs SOPDU split screen
                await pg.click('[data-mode=vs]'); await pg.wait_for_timeout(1200)
                await pg.select_option('#vspd', '4'); await pg.click('#vrun'); await pg.wait_for_timeout(6000)
                await pg.click('#vrun'); await pg.wait_for_timeout(500)
                await pg.locator('.vssplit').screenshot(path=os.path.join(HERE, 'shots', f'split_{w}.png'))
                await pg.screenshot(path=os.path.join(HERE, 'shots', f'split_{w}_page.png'), full_page=True)
                res[f'split_{w}'] = [await pg.inner_text('#stripB'), await pg.inner_text('#stripS')]
                await pg.click('[data-mode=wing]'); await pg.wait_for_timeout(300)
            sw = await pg.evaluate('document.documentElement.scrollWidth')
            res[tag] = dict(errors=errs, scrollWidth=sw, vw=w)
            await pg.close()
        await b.close()
        print(json.dumps(res, indent=1))
asyncio.run(main())
