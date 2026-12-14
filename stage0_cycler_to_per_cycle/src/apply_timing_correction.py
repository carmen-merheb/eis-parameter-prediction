"""Apply the confirmed timing rule to saved cycles; no refits or segmentation.

    python src/apply_timing_correction.py --project . --segmentation-dir segmentation
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from timebase_correction import PiecewiseClock, infer_epochs, correct_cycle_table


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',type=Path,default=Path('.'))
    parser.add_argument('--segmentation-dir',type=Path,default=Path('segmentation'))
    parser.add_argument('--cycle-output-dir',type=Path,
                        help='Default: segmentation/corrected; preserve source tables')
    args=parser.parse_args()
    p=args.project.resolve(); source=args.segmentation_dir.resolve()
    destination=args.cycle_output_dir.resolve() if args.cycle_output_dir else p/'segmentation/corrected'
    destination.mkdir(parents=True,exist_ok=True)
    out=p/'results/timing_update';out.mkdir(parents=True,exist_ok=True)
    policy=json.loads((p/'timing_policy.json').read_text())
    confirmed=set(policy['confirmed_correction_cells'])
    windows=pd.read_csv(p/'results/checkpoint2/primary_window_qc.csv')
    alignment=pd.read_csv(p/'results/checkpoint2/carac_alignment_count_anchored.csv')
    epochs_all, summaries, rows, bins, anchor_checks = [], [], [], [], []
    fig,axes=plt.subplots(4,2,figsize=(12,12),constrained_layout=True)
    for cell in range(1,9):
        t=pd.read_parquet(source/f'B{cell}_cycles.parquet')
        nominal=29.88 if cell in (7,8) else 9.72
        found=infer_epochs(t,nominal,policy['regime_detection']) if cell in confirmed else []
        if cell in confirmed and not found:raise ValueError(f'No sustained short regime found for confirmed cell B{cell}')
        pairs=[(e['sample_start'],e['sample_end']) for e in found]
        clock=PiecewiseClock(pairs,policy['base_retained_sample_interval_s'],policy['short_epoch_time_multiplier'])
        c=correct_cycle_table(t,clock,nominal)
        c['cycling_current_magnitude_A']=policy['cycling_current_magnitude_A']
        c['timebase_rule_confirmed']=cell in confirmed
        c['charge_Ah_from_peak_interval']=c.dur_charge_corrected_s*policy['cycling_current_magnitude_A']/3600
        # Never change the source keys, cycles, voltage extrema or raw columns.
        assert len(c)==len(t)
        for column in ['cycle_idx','sample_start','sample_reversal','sample_end','Vmin','Vmax','dur_charge','dur_discharge']:
            np.testing.assert_array_equal(c[column],t[column])
        assert c.t_start_corrected_s.is_monotonic_increasing
        assert (c.t_end_corrected_s>c.t_start_corrected_s).all()
        c.to_parquet(destination/f'B{cell}_cycles.parquet',index=False)
        marker=pd.read_csv(source/f'B{cell}_markers.csv')
        marker['t_start_corrected_s']=clock.at(marker.sample_start)
        marker['t_end_corrected_s']=clock.at(marker.sample_end)
        marker['duration_corrected_s']=marker.t_end_corrected_s-marker.t_start_corrected_s
        marker.to_csv(destination/f'B{cell}_markers.csv',index=False)
        alignment.loc[alignment.cell==cell,'record_time_corrected_s']=clock.at(
            alignment.loc[alignment.cell==cell,'sample_index'].fillna(0).to_numpy())
        alignment.loc[(alignment.cell==cell)&alignment.sample_index.isna(),'record_time_corrected_s']=np.nan
        alignment.loc[alignment.cell==cell,'timebase_rule_confirmed']=cell in confirmed
        for epoch in found:
            epochs_all.append({'cell':cell,**epoch,'multiplier':policy['short_epoch_time_multiplier'],
                               'effective_sample_interval_s':policy['base_retained_sample_interval_s']*policy['short_epoch_time_multiplier'],
                               'multiplier_source':'user_confirmation',
                               'boundary_source':'duration_regime_inference'})
        active=c.time_correction_applied
        summaries.append({'cell':cell,'n_cycles':len(c),'n_cycles_time_scaled':int(active.sum()),
                          'n_epochs':len(found),
                          'n_flagged_original':int((~t.valid_for_features).sum()),
                          'n_flagged_corrected':int((~c.valid_for_features_corrected).sum()),
                          'raw_median_charge_in_scaled_epoch_s':float(t.loc[active,'dur_charge'].median()) if active.any() else None,
                          'corrected_median_charge_in_scaled_epoch_s':float(c.loc[active,'dur_charge_corrected_s'].median()) if active.any() else None,
                          'current_magnitude_A':policy['cycling_current_magnitude_A'],
                          'campaign_reference_charge_Ah':(.83 if cell in (7,8) else .27),
                          'nominal_protocol_charge_duration_s':(30. if cell in (7,8) else 10.),
                          'nominal_charge_half_cycle_Ah':(30. if cell in (7,8) else 10.)*policy['cycling_current_magnitude_A']/3600,
                          'charge_Ah_from_epoch_median_peak_interval':float(c.loc[active,'charge_Ah_from_peak_interval'].median()) if active.any() else None,
                          'timebase_rule_confirmed':cell in confirmed})
        if cell in (7,8):
            for carac, anchor in policy.get('user_declared_F3_characterisation_anchors',{}).items():
                anchor=int(anchor);carac=int(carac)
                part=c.iloc[:500] if anchor==0 else c.iloc[max(0,anchor-500):anchor]
                expected_dt=1. if carac in (5,6,7) else .5
                observed_dt=np.unique(clock.dt_at(part.sample_start))
                assert len(observed_dt)==1 and observed_dt[0]==expected_dt
                anchor_checks.append({'cell':cell,'carac':carac,'user_declared_cycle_anchor':anchor,
                                      'anchor_source':'user_declared_matches_xlsx',
                                      'window_side':'after_start' if anchor==0 else 'before',
                                      'K':len(part),'cycle_first':int(part.cycle_idx.iloc[0]),
                                      'cycle_last':int(part.cycle_idx.iloc[-1]),
                                      'logging_interval_s':float(observed_dt[0]),
                                      'expected_logging_interval_s':expected_dt,
                                      'logging_interval_check_passed':True,
                                      'median_charge_corrected_peak_interval_s':float(part.dur_charge_corrected_s.median()),
                                      'n_flagged_cycles':int((~part.valid_for_features_corrected).sum()),
                                      'marker_identity_independently_verified':False})
        for _,w in windows[windows.cell==cell].iterrows():
            complete=bool(w.complete_window_detected)
            part=c.iloc[int(w.cycle_first)-1:int(w.cycle_last)] if complete else c.iloc[:0]
            reasons=[]
            number=int((~part.valid_for_features_corrected).sum())
            if not complete:reasons.append('incomplete_window')
            if number:reasons.append('cycle_quality_flags')
            if cell not in confirmed:reasons.append('F3_time_rule_pending')
            reasons.append('alignment_unverified')
            row=w.to_dict()
            row.update(n_flagged_original=int(w.n_flagged_cycles),n_flagged_cycles=number,
                       n_short_half_cycle_flags=int(part.flags_corrected.str.contains('short_half_cycle').sum()),
                       median_charge_corrected_s=float(part.dur_charge_corrected_s.median()) if len(part) else None,
                       median_discharge_corrected_s=float(part.dur_discharge_corrected_s.median()) if len(part) else None,
                       record_time_start_corrected_s=float(part.t_start_corrected_s.iloc[0]) if len(part) else None,
                       record_time_end_corrected_s=float(part.t_end_corrected_s.iloc[-1]) if len(part) else None,
                       timebase_rule_confirmed=cell in confirmed,cycling_current_magnitude_A=policy['cycling_current_magnitude_A'],
                       ready_for_feature_extraction=False,blocking_reasons=';'.join(reasons))
            rows.append(row)
        n=len(c);cuts=np.arange(0,n+5000,5000)
        for group,block in c.groupby(pd.cut(c.cycle_idx,cuts),observed=True):
            bins.append({'cell':cell,'cycle_end':int(group.right),
                         'raw_median_charge_s':float(block.dur_charge.median()),
                         'corrected_median_charge_s':float(block.dur_charge_corrected_s.median())})
        block=pd.DataFrame([b for b in bins if b['cell']==cell]);ax=axes.flat[cell-1]
        ax.plot(block.cycle_end/1000,block.raw_median_charge_s,color='0.6',ls='--',label='Original 0.5 s assumption')
        ax.plot(block.cycle_end/1000,block.corrected_median_charge_s,label='Confirmed logging interval')
        ax.set(title=f'B{cell}',xlabel='Detected cycles (thousands)',ylabel='Median charge duration (s)',ylim=(0,45 if cell in (7,8) else 15))
        ax.grid(alpha=.2)
        print(f'B{cell}: {int(active.sum()):,} cycle times scaled; {int((~c.valid_for_features_corrected).sum()):,} flags remain',flush=True)
    axes.flat[0].legend(fontsize=8)
    fig.suptitle('Same confirmed 1.0 s logging epoch in all eight cells; 0.5 s elsewhere')
    fig.savefig(out/'corrected_duration_regimes.png',dpi=150)
    fig.savefig(out/'corrected_duration_regimes.svg');plt.close(fig)
    epochs=pd.DataFrame(epochs_all);epochs.to_csv(out/'timing_epochs.csv',index=False)
    pd.DataFrame(summaries).to_csv(out/'timing_correction_summary.csv',index=False)
    pd.DataFrame(rows).to_csv(out/'primary_window_qc_corrected.csv',index=False)
    pd.DataFrame(bins).to_csv(out/'duration_regimes_corrected.csv',index=False)
    pd.DataFrame(anchor_checks).to_csv(out/'F3_user_anchor_timing_check.csv',index=False)
    alignment.to_csv(out/'carac_alignment_with_corrected_time.csv',index=False)
    (destination/'piecewise_clock.json').write_text(json.dumps({'policy':policy,'epochs':epochs_all},indent=2))
    verify={'all_eight_saved_tables_processed':True,'source_sample_indices_cycle_counts_and_voltages_preserved':True,
            'confirmed_timing_cells':sorted(confirmed),'F3_equivalent_doubling_pending':[x for x in [7,8] if x not in confirmed],
            'cycling_current_magnitude_A':policy['cycling_current_magnitude_A'],
            'production_EIS_fitting_or_bootstrap_repeated':False,'raw_segmentation_repeated':False,
            'alignment_verified':False,'features_or_training_computed':False,
            'rule_source':'user_confirmation; interval boundaries inferred from durations',
            'clock_helper_sha256':hashlib.sha256((p/'src/timebase_correction.py').read_bytes()).hexdigest()}
    verify['user_declared_F3_anchor_timing_checks_passed']=len(anchor_checks)==16 and all(x['logging_interval_check_passed'] for x in anchor_checks)
    (out/'verification.json').write_text(json.dumps(verify,indent=2))


if __name__=='__main__':main()
