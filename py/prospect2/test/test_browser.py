#
# See top-level LICENSE.rst file for Copyright information

"""
Tier 4 (opt-in: pytest -m browser): load a page in headless Chrome, check that
there are no JS errors, that the browser's decodeQ2() gives the same flux and
model as the Python decoder, and that the filter box's parseIdList() reads
fiber lists like util.parse_fiberlist (-f).  Chrome comes from $CHROME, the macOS app, or
google-chrome / chromium on $PATH; skipped if none is found.
"""

import os, re, sys, json, signal, shutil, subprocess
import numpy as np
import pytest

from prospect2.page import make_html
from prospect2.util import parse_fiberlist
from prospect2.test.util import (synthetic_spectra, synthetic_zcat, synthetic_models, decode_q2, payload_from_html,
                                 synthetic_page, TARGETID0)
from prospect2.test.test_grouping import tile_spectra, healpix_spectra

pytestmark = pytest.mark.browser

#- fiber lists that the filter box and -f must read the same way
FIBERLISTS = ['10', '10,20', '30-40', '50:60', '10,20,30-40,50:60', '0', '4999', '7,', '1-1', '5:6', '3,3']
#- ... and single numbers that the filter box (only) reads as TARGETIDs: >= 5000 or < 0
TIDTOKENS = ['5000', '39628266889283065', '-1']

#- injected after the app: waits for decoding, then logs per-spectrum sums and parsed fiber lists
CHECK_JS = """<script>
const P2LISTS = __FIBERLISTS__, P2TIDS = __TIDTOKENS__;
setTimeout(() => {
  const sums = a => Array.from({length: D.nspec}, (_, s) => {
    let sm = 0, nnan = 0;
    for (let k = 0; k < NW; k++) { const v = a[s * NW + k]; if (Number.isFinite(v)) sm += v; else nnan++; }
    return [sm, nnan];
  });
  const ids = tok => { const r = parseIdList(tok); return r && { fibers: r.fibers, tids: [...r.tids] }; };
  console.log("P2CHECK " + JSON.stringify({flux: sums(FLUX), model: sums(MODEL),
                                           lists: P2LISTS.map(ids), tids: P2TIDS.map(ids)}));
}, 3000);
</script>
</body>"""


def _chrome():
    for c in (os.environ.get('CHROME'), '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
              shutil.which('google-chrome'), shutil.which('chromium'), shutil.which('chromium-browser')):
        if c and os.path.exists(c):
            return c
    return None


def _run_chrome(chrome, page, tmp_path, timeout=60, tries=2):
    """
    Load `page` in headless Chrome; return its stderr (the console log).  A
    hung Chrome is killed with all its helper processes and retried once.
    """
    cmd = [chrome, '--headless=new', '--disable-gpu', '--disable-dev-shm-usage',
           '--no-first-run', '--no-default-browser-check',
           '--window-size=1600,1100', '--virtual-time-budget=8000', '--enable-logging=stderr', '--v=0',
           f'--screenshot={tmp_path / "page.png"}']
    for attempt in range(tries):
        #- Linux (CI): a fresh profile per launch, else a hung Chrome's leftover helper processes
        #- hold the shared profile and every later launch hangs too.  Not on macOS: there, with
        #- --user-data-dir, headless Chrome hangs instead of exiting.
        profile = [] if sys.platform == 'darwin' else [f'--user-data-dir={tmp_path / f"profile{attempt}"}']
        proc = subprocess.Popen(cmd + profile + [f'file://{page}#i=1'], stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True, start_new_session=True)
        try:
            return proc.communicate(timeout=timeout)[1]
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)       #- Chrome and all its helpers
            err = proc.communicate()[1]
    tail = '\n'.join(err.splitlines()[-30:])
    pytest.fail(f'headless Chrome hung {tries} times ({timeout} s each); end of its log:\n{tail}')


def _run_page(html, inject, tmp_path, expect_error=None):
    """
    Load `html` with the script `inject` added before </body> in headless
    Chrome; assert no JS errors (or exactly the error `expect_error`, a
    substring); return the JSON that the script logged as "P2CHECK <json>".
    """
    chrome = _chrome()
    if chrome is None:
        pytest.skip('no Chrome found (set $CHROME)')
    page = tmp_path / 'page.html'
    page.write_text(html.replace('</body>', inject, 1), encoding='utf-8')

    out = _run_chrome(chrome, page, tmp_path)
    console = [line for line in out.splitlines() if 'CONSOLE' in line]
    errors = [line for line in console if 'Uncaught' in line or 'Error' in line]
    if expect_error:
        assert errors and all(expect_error in e for e in errors), '\n'.join(errors) or 'no error'
    else:
        assert not errors, '\n'.join(errors)
    m = re.search(r'"P2CHECK (.*)", source', out)
    assert m, 'page did not report its check:\n' + '\n'.join(console)
    return json.loads(m.group(1))


def test_page_loads_and_decodes(tmp_path):
    sp = synthetic_spectra(nspec=3)
    sp.ivar['z'][1] = 0                   #- a masked camera
    for b in sp.bands:                    #- and a spectrum with no data
        sp.ivar[b][2] = 0
    html = make_html(sp, zcat=synthetic_zcat(sp), models=synthetic_models(sp, 1.5), alt_models=0)
    check = CHECK_JS.replace('__FIBERLISTS__', json.dumps(FIBERLISTS)).replace('__TIDTOKENS__', json.dumps(TIDTOKENS))
    js = _run_page(html, check, tmp_path)

    flux, _, model, _ = decode_q2(payload_from_html(html))
    for name, arr in (('flux', flux), ('model', model)):
        a = arr.astype(np.float32)            #- JS decodes into Float32Arrays
        expected = [[float(np.nansum(r.astype(np.float64))), int(np.isnan(r).sum())] for r in a]
        for (jsum, jnan), (psum, pnan) in zip(js[name], expected):
            assert jnan == pnan, f'{name}: masked pixel counts differ'
            assert np.isclose(jsum, psum, rtol=1e-6, atol=1e-6), f'{name}: sums differ'

    #- fiber lists: JS ranges expand to the same fibers as parse_fiberlist
    for spec, ids in zip(FIBERLISTS, js['lists']):
        assert ids is not None and not ids['tids'], spec
        jsfibers = sorted(f for a, b in ids['fibers'] for f in range(a, b + 1))
        assert jsfibers == sorted(parse_fiberlist(spec).tolist()), spec
    #- documented difference: in the filter box, numbers >= 5000 or < 0 are TARGETIDs
    for tok, ids in zip(TIDTOKENS, js['tids']):
        assert ids == {'fibers': [], 'tids': [tok]}, tok


#- reports what the info panel and help overlay show
INFO_JS = """<script>
setTimeout(() => {
  console.log("P2CHECK " + JSON.stringify({radec: $("radec").textContent, cut: $("cut").closest(".cutout").hidden,
    title: $("t-title").textContent, prov: $("provtab").textContent, provHidden: $("provenance").hidden,
    tooltip: $("srcname").title}));
}, 3000);
</script>
</body>"""


def test_minimal_fibermap_page(tmp_path):
    #- TARGETID-only fibermap: the page still works, without coordinates or cutout
    from astropy.table import Table
    sp = synthetic_spectra(nspec=2)
    sp.fibermap = Table(dict(TARGETID=sp.fibermap['TARGETID']))
    js = _run_page(make_html(sp, alt_models=0), INFO_JS, tmp_path)
    assert js['radec'] == 'no coordinates' and js['cut'] and js['title'] == f'Target {TARGETID0 + 1}'
    assert js['provHidden'] is False and js['prov'] == 'sourceprospect2' and js['tooltip'] == ''


def test_provenance_display(tmp_path):
    sp = synthetic_spectra(nspec=2)
    prov = dict(source='coadd-x.fits', redrock='redrock-x.fits', model_source='rrmodel-x.fits')
    html = make_html(sp, zcat=synthetic_zcat(sp), models=synthetic_models(sp), provenance=prov, alt_models=0)
    js = _run_page(html, INFO_JS, tmp_path)
    assert js['tooltip'] == 'redrock: redrock-x.fits\nmodel: rrmodel-x.fits'
    assert js['prov'] == 'sourcecoadd-x.fitsredrockredrock-x.fitsmodelrrmodel-x.fits'


#- reports the VI keys, list labels, and the title bar of the selected spectrum (#i=1)
KEYS_JS = """<script>
setTimeout(() => {
  console.log("P2CHECK " + JSON.stringify({keys: T.map(t => t.key), labels: T.map(shortLabel),
    title: $("t-title").textContent, sub: $("t-sub").textContent,
    goto: [...$("t-sub").querySelectorAll("[data-goto]")].map(a => +a.dataset.goto)}));
}, 3000);
</script>
</body>"""


def test_tile_keys_and_labels(tmp_path):
    #- same targets on two tiles: VI keys TILEID:FIBER:NIGHT, tile:fiber labels, "also" links
    a, b = tile_spectra(1496, nspec=2), tile_spectra(2000, night=20250101, nspec=2)
    js = _run_page(make_html([a, b], alt_models=0), KEYS_JS, tmp_path)
    assert js['keys'] == ['1496:0:20240214', '1496:1:20240214', '2000:0:20250101', '2000:1:20250101']
    assert js['labels'] == ['1496:0', '1496:1', '2000:0', '2000:1']
    assert js['title'] == 'Fiber 1'
    assert js['sub'] == f'{TARGETID0 + 1} · main/dark1b · tile 1496 · night 20240214 · also tile 2000 night 20250101'
    assert js['goto'] == [3]


def test_healpix_keys_and_labels(tmp_path):
    a, b = healpix_spectra('main', 'dark', nspec=2), healpix_spectra('sv3', 'dark', nspec=2)
    js = _run_page(make_html([a, b], alt_models=0), KEYS_JS, tmp_path)
    assert js['keys'] == [f'{s}:dark:{TARGETID0 + i}' for s in ('main', 'sv3') for i in range(2)]
    assert js['labels'] == ['#0', '#1', '#2', '#3']
    assert js['title'] == f'Target {TARGETID0 + 1}'
    assert js['sub'] == 'main/dark · also sv3/dark' and js['goto'] == [3]


#- reports alternate-fit model rows and their owners, and the source shown for spectrum #i=1
STACK_JS = """<script>
setTimeout(() => {
  const sums = [];
  for (let r = 0; r < AMODEL.length / NW; r++) { let sm = 0; for (let k = 0; k < NW; k++) sm += AMODEL[r * NW + k]; sums.push(sm); }
  const m = T.map(t => t.zfits ? t.zfits.map(f => f.m) : null);
  console.log("P2CHECK " + JSON.stringify({sums, m, tooltip: $("srcname").title, tgt: $("tgt").textContent}));
}, 3000);
</script>
</body>"""


def test_stacked_page(tmp_path):
    from prospect2 import stack
    a = synthetic_page(nspec=3, source='coadd-a.fits', owner=((0, 1), (1, 2)))
    b = synthetic_page(nspec=3, source='coadd-b.fits', owner=((0, 2),), FIBER=[10, 11, 12])
    page = stack([a, b[[2, 1, 0]]])          #- b reversed: its alt row now belongs to spectrum 5
    html = page.to_html()
    js = _run_page(html, STACK_JS, tmp_path)
    p = payload_from_html(html)
    assert p['arrays']['amodel']['owner'] == [[0, 1], [1, 2], [5, 2]]
    assert js['m'] == [[-1, 0, -1], [-1, -1, 1], None, None, [-1, -1, -1], [-1, -1, 2]]
    amodel = decode_q2(p)[3].astype(np.float32)
    assert np.allclose(js['sums'], amodel.astype(np.float64).sum(axis=1), rtol=1e-6)
    assert js['tooltip'] == '2 sources:\ncoadd-a.fits\ncoadd-b.fits'
    assert 'Sourcecoadd-a.fits' in js['tgt']


BODY_JS = """<script>
setTimeout(() => { console.log("P2CHECK " + JSON.stringify({body: document.body.textContent})); }, 1000);
</script>
</body>"""


def test_incompatible_format_banner(tmp_path):
    sp = synthetic_spectra(nspec=2)
    html = make_html(sp, alt_models=0)
    from prospect2.pagedata import FORMAT_VERSION
    tag = f'"format_version":"{FORMAT_VERSION}"'
    assert tag in html
    js = _run_page(html.replace(tag, '"format_version":"9.0"'), BODY_JS, tmp_path, expect_error='page data format 9.0')
    assert 'Incompatible page data' in js['body'] and 'format 9.0' in js['body']
    #- a newer minor of the same major is displayed
    major, minor = map(int, FORMAT_VERSION.split('.'))
    newer_js = """<script>
setTimeout(() => { console.log("P2CHECK " + JSON.stringify({
  incompatible: [...document.querySelectorAll("h2")].some(h => h.textContent.includes("Incompatible")), ntargets: T.length})); }, 1000);
</script>
</body>"""
    js = _run_page(html.replace(tag, f'"format_version":"{major}.{minor + 1}"'), newer_js, tmp_path)
    assert js == dict(incompatible=False, ntargets=2)


FACTS_JS = """<script>
setTimeout(() => { console.log("P2CHECK " + JSON.stringify({facts: $("facts").textContent, nofit: T.map(noFit)})); }, 3000);
</script>
</body>"""


def test_fit_display_with_partial_zcat(tmp_path):
    #- a zcat without CHI2/DELTACHI2/NPIXELS still shows its fit; no zcat at all shows "no fit"
    sp = synthetic_spectra(nspec=2)
    zcat = synthetic_zcat(sp)
    zcat.remove_columns(['CHI2', 'DELTACHI2', 'NPIXELS'])
    js = _run_page(make_html(sp, zcat=zcat, models=synthetic_models(sp), alt_models=0), FACTS_JS, tmp_path)
    assert js['nofit'] == [False, False] and 'GALAXY' in js['facts'] and '0.50000' in js['facts']
    js = _run_page(make_html(sp, alt_models=0), FACTS_JS, tmp_path)
    assert js['nofit'] == [True, True] and 'no fit' in js['facts']
