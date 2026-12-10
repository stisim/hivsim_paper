"""
Analysis 30: real EMOD with the campaign behind the published results, campaign_Malawi_20220422_recalib.json, over the
129 distinct parameter vectors of Daniel's 250 sets x seeds 1-2, as analysis 25 (same jobs, same seeds), in two arms:
  pub   the 2022 campaign, Accessibility_and_Risk_IP_Overlay and Demographics_Malawi.json from github.com/BershteynLab/MWI_MIHPSA
        at 87ebf00 (8 Nov 2023, the commit after the published 2023_11_04 experiment; the campaign was edited in 2024-25), i.e. as published
  mort  the same with the mortality fix (ResultScaleFactor x1000; the Demographics file is then identical to ours)
Both use our config.json (identical to that repo's except Simulation_Duration and reports, which run_emod sets).

    python launch.py ARM [--cores 150] [--sets 0 --years 1995]   # ARM: pub or mort
"""
import sys
import argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

here = Path(__file__).resolve().parent
repo = here.parents[1]
sys.path.insert(0, str(repo / 'models' / 'emod' / 'reference'))
import run_emod as r # noqa: E402

CAMPAIGN = 'campaign_Malawi_20220422_recalib.json'
INPUTS = dict(pub=r.outroot / 'in2022_pub', mort=r.outroot / 'in2022_mort')
SEEDS = [1, 2]


def use_2022():
    r.CAMPAIGN = CAMPAIGN # run_emod reads its campaign file name from this module global


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('arm', choices=list(INPUTS))
    ap.add_argument('--cores', type=int, default=150)
    ap.add_argument('--sets', type=int, nargs='*', help='only these parameterization_ids (smoke test)')
    ap.add_argument('--years', type=float, default=2025)
    a = ap.parse_args()
    import importlib.util # analysis 25's set map (its launch.py)
    spec = importlib.util.spec_from_file_location('launch25', next((repo / 'analyses').glob('25_*')) / 'launch.py')
    l25 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(l25)
    set_map, META = l25.set_map, l25.META
    s = set_map()
    reps = s[s.parameterization_id == s.rep_pid]
    if a.sets:
        reps = reps[reps.parameterization_id.isin(a.sets)]
    pmap = r.load_param_map()
    outdir = r.outroot / (f'a30_{a.arm}' if not a.sets else f'a30_{a.arm}_smoke')
    jobs = [(int(row.parameterization_id), r.map_sample(row.drop(META + ['rep_pid']).to_dict(), pmap), row.run_number, a.years, outdir,
             False, False, False, [], True, seed, INPUTS[a.arm], True) for seed in SEEDS for _, row in reps.iterrows()]
    print(f'{a.arm}: {len(reps)} distinct sets x {len(SEEDS)} seeds = {len(jobs)} runs -> {outdir}', flush=True)
    with ProcessPoolExecutor(min(a.cores, len(jobs)), initializer=use_2022) as ex:
        for pid, rc, dt in ex.map(r.run_one, jobs):
            print(f'set {pid}: {"ok" if rc == 0 else f"FAILED rc={rc}"} ({dt / 60:.1f} min)', flush=True)
