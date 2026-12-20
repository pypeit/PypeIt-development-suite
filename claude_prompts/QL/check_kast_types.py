"""Compare the qlview Img Type with PypeItSetup frame types for all Kast dev-suite files."""
import sys, time
from pathlib import Path
from astropy.io import fits
from pypeit.pypeitsetup import PypeItSetup
from pypeit.spectrographs.util import load_spectrograph
from pypeit.display.qlview import spectrograph_support

raw = Path(sys.argv[1])
label = {'bias': 'Bias', 'dark': 'Dark', 'arc': 'Arc', 'tilt': 'Arc', 'pixelflat': 'Flat',
         'illumflat': 'Flat', 'trace': 'Flat', 'standard': 'Standard', 'science': 'Science'}
order = ['bias', 'dark', 'arc', 'pixelflat', 'standard', 'science']
nbad = ntot = 0
for name in ['shane_kast_blue', 'shane_kast_red']:
    spec = load_spectrograph(name)
    for setup in sorted(p for p in (raw / name).iterdir() if p.is_dir()):
        files = sorted(str(f) for f in setup.iterdir() if '.fits' in f.name)
        ps = PypeItSetup.from_rawfiles(files, name)
        ps.run(setup_only=True)
        t = time.time()
        for row in ps.fitstbl:
            if row['filename'].startswith('#'):
                print('  skipped (commented out by PypeItSetup):', row['filename']); continue
            f = Path(row['directory']) / row['filename']
            hdr = fits.getheader(f)
            info = spec.qlview_raw_info(hdr)
            types = [] if row['frametype'] is None else row['frametype'].split(',')
            first = next((t_ for t_ in order if t_ in types), None)
            expected = 'N/A' if first is None else label[first]
            match = spectrograph_support.match_header_name(hdr)
            ntot += 1
            if info['IMTYPE'] != expected or match != name:
                nbad += 1
                print(f'MISMATCH {name}/{setup.name}/{f.name}: qlview={info["IMTYPE"]} '
                      f'pypeit={row["frametype"]} match={match}')
        print(f'{name}/{setup.name}: {len(ps.fitstbl)} files, '
              f'{(time.time()-t)/len(ps.fitstbl)*1e3:.1f} ms/file for raw_info+header')
print(f'{nbad} disagreements out of {ntot}')
