"""Check that load_config sent right after start_local_plugin is applied (headless Ginga)."""
import os, subprocess, sys, time
from ginga.util import grc
port = 9919
env = dict(os.environ, QT_QPA_PLATFORM='offscreen')
p = subprocess.Popen([os.path.join(sys.prefix, 'bin', 'ginga'), f'--rcport={port}',
                      '--modules=RC,SlitWavelength', '--disable-plugins=SAMP,Catalogs'],
                     env=env, stdout=subprocess.DEVNULL, stderr=open('ginga_err3.log', 'w'))
try:
    viewer = grc.RemoteClient('localhost', port)
    for i in range(60):
        try:
            viewer.shell().get_current_workspace(); break
        except Exception:
            time.sleep(0.5)
    sh = viewer.shell()
    sh.add_channel('QuickLook')
    # Same sequence as launch_qlview, with no pause in between
    sh.start_local_plugin('QuickLook', 'QLView')
    print('load_config ->', sh.call_local_plugin_method('QuickLook', 'QLView', 'load_config',
                                                        [sys.argv[1]], {}))
    st = sh.call_local_plugin_method('QuickLook', 'QLView', 'status', [], {})
    print('redux_path:', st['redux_path'])
    for attr in ['config_file', 'reduction_timeout']:
        print(attr, sh.call_local_plugin_method('QuickLook', 'QLView', '__getattribute__',
                                                [attr], {}))
    # A missing file: the error is not passed back over RC
    print('missing ->', sh.call_local_plugin_method('QuickLook', 'QLView', 'load_config',
                                                    ['/no/such.cfg'], {}))
finally:
    p.terminate(); p.wait(10)
