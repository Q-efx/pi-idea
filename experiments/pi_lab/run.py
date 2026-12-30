"""Reproduce the three paired comparisons. Run with Python 3.12 and NumPy 2.5.4."""
import json
import sys

try:
    import orx_run as orx
except Exception:
    class _Off:
        def __getattr__(self, name): return self
        def __call__(self, *args, **kwargs): return self
        def __enter__(self): return self
        def __exit__(self, *exc): return False
    orx = _Off()


def main():
    progress = orx.progress(total=1, phase="setup", unit="environment", interval=0)
    import numpy as np
    import masks
    import vibration
    import integration
    import preparation
    import randomize
    print("Half-turn tests", sys.version, "NumPy", np.__version__)
    print("Oscillators", vibration.FREQUENCIES, "damping", vibration.ZETA)
    print("Integration", integration.CASES, "pilot", integration.ANGLES,
          "seed root 20261230", "split", integration.SPLIT)
    progress.step(1)
    summary = {}
    for name, module in [('masks', masks), ('vibration', vibration), ('integration', integration)]:
        with progress.phase(name, total=1, unit="suite") as stage:
            rows = module.run()
            print("DATA", name, json.dumps(rows, allow_nan=False, separators=(',', ':')))
            for row in rows:
                stage.row(name, **row)
            if name == 'masks':
                for method in ('nominal', 'two_sums', 'oracle', 'greedy'):
                    subset = [r for r in rows if r['case'].startswith('random') and r['method']==method]
                    vals = {k:float(np.mean([r[k] for r in subset]))
                            for k in ('ideal','jitter','heavy','independent')}
                    vals['optimal_count'] = sum(r['optimal'] for r in subset)
                    print("MASK_MEANS", method, json.dumps(vals))
                    summary[method] = vals['jitter']
            elif name == 'vibration':
                summary['dual_worst'] = max(r['residual_vs_step'] for r in rows
                                            if r['method']=='dual_convolution')
            else:
                summary['grid_alias'] = next(r['rmse'] for r in rows
                    if r['case']=='grid_alias_128' and r['method']=='rotated_grid')
            stage.step(1, **summary)
    with progress.phase("preparation", total=1, unit="suite") as stage:
        rows = preparation.run()
        print("DATA preparation", json.dumps(rows, allow_nan=False, separators=(',', ':')))
        for row in rows:
            stage.row('preparation', **row)
            if row['model']=='shared' and row['rms']==.1:
                summary[row['scenario']+'_return'] = row['parity']
        stage.step(1, **summary)
    with progress.phase("randomize", total=1, unit="suite") as stage:
        rows = randomize.run()
        print("DATA randomize", json.dumps(rows, allow_nan=False, separators=(',', ':')))
        for row in rows:
            stage.row('randomize', **row)
            if row['model']=='shared' and row['rms']==.1:
                summary[row['method']+'_worst_return'] = row['worst']
        stage.step(1, **summary)
    print("SUMMARY", json.dumps(summary, allow_nan=False))


if __name__ == "__main__":
    main()
