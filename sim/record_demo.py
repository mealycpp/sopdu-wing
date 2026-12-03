"""Record a capability tour of sim/index.html as a webm (Playwright), three.js served locally.
Usage: python3 sim/record_demo.py OUT_DIR"""
import sys, os, asyncio
from playwright.async_api import async_playwright
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
THREE = '/tmp/threejs/package'
PFX = 'https://cdn.jsdelivr.net/npm/three@0.160.0/'
W, H = 1280, 760

CAP = """
(() => { let d = document.getElementById('__cap'); if (!d) { d = document.createElement('div'); d.id='__cap';
 d.style.cssText='position:fixed;left:50%;bottom:26px;transform:translateX(-50%);z-index:99999;background:rgba(10,18,40,.88);color:#fff;font:600 19px/1.35 system-ui,sans-serif;padding:12px 22px;border-radius:12px;border:1px solid #d4af37;box-shadow:0 6px 24px rgba(0,0,0,.35);max-width:1050px;text-align:center;transition:opacity .3s';
 document.body.appendChild(d);} d.innerHTML = ARG; d.style.opacity = ARG ? 1 : 0; })()
"""

async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch(args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'])
        ctx = await b.new_context(viewport={'width': W, 'height': H}, record_video_dir=OUT,
                                  record_video_size={'width': W, 'height': H}, color_scheme='dark')
        pg = await ctx.new_page()
        async def route(r):
            fn = os.path.join(THREE, r.request.url[len(PFX):])
            if os.path.exists(fn): await r.fulfill(path=fn, content_type='application/javascript')
            else: await r.fulfill(status=404, body='nf')
        await pg.route(PFX + '**', route)
        await pg.goto('file://' + os.path.join(HERE, 'index.html'))
        await pg.wait_for_timeout(3000)
        async def cap(t, ms):
            await pg.evaluate(CAP.replace('ARG', repr(t))); await pg.wait_for_timeout(ms)
        async def click(sel):
            await pg.evaluate('s => document.querySelector(s).click()', sel); await pg.wait_for_timeout(250)

        await click('nav.modes [data-mode=wing]'); await pg.wait_for_timeout(1500)
        await pg.evaluate("window.__sim.view('iso'); window.__sim.setPlay(true)")
        await cap('<span style="color:#d4af37">SOPDU</span> bionic bird · rev D wing simulator · RSCL @ Cal Poly Pomona', 4500)
        await pg.evaluate("document.querySelector('.stage').scrollIntoView({block:'start'})")
        await cap('Both wings flapping — passive twist computed from the real rod layout, shown 12× slow', 5000)
        for v, t in [('front', 'Front view: ±20° stroke, gull-tip planform'), ('tip', 'Tip view: the wing twists nose-down on the downstroke'),
                     ('top', 'Top view: 4 TPU feather panels on a telescoped carbon spar'), ('iso', '')]:
            await click(f'[data-v={v}]');
            if t: await cap(t, 3500)
        await pg.evaluate("window.__sim.setColor(true)")
        await cap('Colour mode: passive twist along the span', 4500)
        await pg.evaluate("window.__sim.setColor(2)")
        await cap('Colour mode: effective angle of attack — amber/red = stall risk', 4500)
        await pg.evaluate("window.__sim.setAero(true, false)")
        await cap('Aero view: force arrows per strip + relative wind', 5000)
        await pg.evaluate("window.__sim.setAero(true, true)")
        await cap('Split view: lift (blue) and thrust (orange) components', 5000)
        await pg.evaluate("document.querySelector('.aero').scrollIntoView({block:'start', behavior:'smooth'})")
        await cap('How flapping makes thrust: chord section, freestream + plunge = tilted wind', 6500)
        await pg.evaluate("document.querySelector('#tiles').scrollIntoView({block:'start', behavior:'smooth'})")
        await cap('Live results: lift/weight, thrust, power, twist, stall margins', 4500)
        await pg.evaluate("document.querySelector('.ctrl').scrollIntoView({block:'start', behavior:'smooth'})")
        for sel, t in [('#pcruiseF', 'Preset: cruise + feathering servo'), ('[data-p=all1]', 'Preset: uxcell 1.0 mm rods everywhere'),
                       ('[data-p=revC]', 'Preset: rev D current build'), ('#pcruise', 'Preset: recommended cruise')]:
            await click(sel); await cap(t, 2600)
        await pg.evaluate("document.querySelector('.plots').scrollIntoView({block:'start', behavior:'smooth'})")
        await cap('Twist vs span · forces over one cycle · outer-wing angle of attack', 5000)
        await pg.evaluate("window.scrollTo({top:0})")
        await click('nav.modes [data-mode=vs]')
        await pg.evaluate("(() => { const s = document.getElementById('vspd'); s.value = '2'; s.dispatchEvent(new Event('change')); })()")
        await cap('Mode 2: real Herring gull vs SOPDU — same air, same model, run in parallel', 3500)
        await click('#vrun')
        await cap('Each view chases its own vehicle; altitude autopilot works on flap frequency', 9000)
        await pg.evaluate("document.querySelector('.vsread').scrollIntoView({block:'center', behavior:'smooth'})")
        await cap('Live readout: altitude, airspeed, frequency, thrust/drag, power', 6000)
        await pg.evaluate("document.querySelector('#vs .plots').scrollIntoView({block:'center', behavior:'smooth'})")
        await cap('Altitude, airspeed and mechanical power traces', 7000)
        await pg.evaluate("window.scrollTo({top:0, behavior:'smooth'})")
        await cap('Designed by Dr. Mohamed El-Hadedy, Director of RSCL · github.com/mealycpp/sopdu-wing', 4500)
        await ctx.close(); await b.close()

asyncio.run(main())
