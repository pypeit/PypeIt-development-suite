"""Headless smoke test of Build #2 in a real Ginga viewer, driven over RC."""
import os, subprocess, sys, time, json
from ginga.util import grc
port = 9918
env = dict(os.environ, QT_QPA_PLATFORM='offscreen')
p = subprocess.Popen([os.path.join(sys.prefix, 'bin', 'ginga'), f'--rcport={port}',
                      '--modules=RC,SlitWavelength', '--disable-plugins=SAMP,Catalogs'],
                     env=env, stdout=subprocess.DEVNULL, stderr=open('ginga_err2.log', 'w'))
call = None
try:
    viewer = grc.RemoteClient('localhost', port)
    for i in range(60):
        try:
            viewer.shell().get_current_workspace(); break
        except Exception:
            time.sleep(0.5)
    sh = viewer.shell()
    sh.add_channel('QuickLook')
    sh.start_local_plugin('QuickLook', 'QLView')
    time.sleep(2)
    call = lambda m, *a: sh.call_local_plugin_method('QuickLook', 'QLView', m, list(a), {})
    print('initial:', json.dumps(call('status')))
    call('_set_spectrograph', 'keck_mosfire')
    print('mosfire detect_ab_enabled:', call('status')['detect_ab_enabled'])
    call('_set_spectrograph', 'shane_kast_blue')
    raw = '/Users/xavier/Projects/PypeIt/PypeIt-development-suite/RAW_DATA/shane_kast_blue/600_4310_d55/b27.fits.gz'
    call('open_raw_file', raw)
    call('_on_cal_found', sys.argv[1])
    call('render_slits_cb', None)
    print('after render:', json.dumps(call('status'), indent=1))
finally:
    p.terminate(); p.wait(10)
