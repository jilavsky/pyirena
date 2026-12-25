import os, json, numpy as np, logging
logging.disable(logging.CRITICAL)
os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/io/state'
os.environ['QT_QPA_PLATFORM']='offscreen'
from pathlib import Path
sf = Path('/tmp/pyirena_review/io/state/state.json')
if sf.exists(): sf.unlink()
from pyirena.state.state_manager import StateManager, text_import_settings
# 1. lost update between two managers (two panels)
ds = StateManager(); ds.save()
sizes_panel = StateManager()            # Sizes panel opened: snapshot of whole state
ds.set('data_selector','q_unit','1/nm'); ds.save()   # user changes Q unit in Configure
print('after configure:', text_import_settings())
sizes_panel.update('sizes', {'n_bins': 123}); sizes_panel.save()   # sizes closeEvent
print('after sizes panel close:', text_import_settings())
# 2. non-serialisable value -> truncated file
sm = StateManager(); sm.set('sizes','r_min', np.float64(10)); print('np.float64 ok:', sm.save())
sm.set('sizes','n_bins', np.int64(10)); print('save with np.int64:', sm.save())
print('file size after failed save:', sf.stat().st_size, repr(sf.read_text()[-60:]))
sm2 = StateManager(); print('reload q_unit:', sm2.get('data_selector','q_unit'), 'loaded ok?', sm2.load())
# 3. corrupt file silently replaced
sf.write_text('{"data_selector": {"q_unit": "1/nm"}, "sizes": {"n_bins": 77')
sm3 = StateManager(); print('corrupt ->', sm3.get('data_selector','q_unit')); sm3.save()
print('after save, bak files:', [p.name for p in sf.parent.iterdir()])
# 4. null section
sf.write_text('{"sizes": null}')
sm4 = StateManager(); print('sizes null ->', type(sm4.get('sizes')))
sf.write_text('{"modeling": {"schema_version": "3"}}')
sm5 = StateManager(); print('str ver ->', sm5.get('modeling','schema_version'))
