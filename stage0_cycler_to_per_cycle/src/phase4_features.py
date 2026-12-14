"""Extract exploratory Checkpoint 3 feature candidates from saved cycles.

    python src/phase4_features.py --project . --data-dir data --corrected-dir segmentation/corrected

No EIS fitting, bootstrap, global segmentation, supervised selection or
model evaluation is performed. Alternative schedules/grids are sensitivities
of the same measured labels. Source alignment identities remain provisional.
"""
from __future__ import annotations
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from features import (FEATURE_UNITS,COMPACT_MEDIAN_FEATURES,cycle_features,
                      paired_bottom_resistance,aggregate_cycle_features)
from timebase_correction import PiecewiseClock


def excluded(cell,carac,policy):
    return carac in policy["global_caracs"] or carac in policy["cell_caracs"].get(str(cell),[])


def planned_window_bounds(window,n_cycles,alignment):
    """Bounds and following-characterization barriers, including excluded labels."""
    reasons=[]
    complete=bool(window.complete_window_detected) and pd.notna(window.cycle_first) and pd.notna(window.cycle_last)
    lo,hi=(int(window.cycle_first)-1,int(window.cycle_last)) if complete else (0,0)
    if not complete or lo<0 or hi>n_cycles:
        reasons.append("incomplete_scheduled_window");complete=False
    if complete and window.side=="after":
        future=alignment[(alignment.cell==window.cell)&(alignment.schedule_source==window.schedule_source)&(alignment.carac>window.carac)&alignment.cycle_idx_detected.notna()]
        if len(future) and hi>=future.cycle_idx_detected.min():
            reasons.append("BOL_window_reaches_next_characterization" if window.carac==1 else "post_window_reaches_next_characterization")
            complete=False
    return lo,hi,complete,reasons


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project",type=Path,default=Path("."))
    parser.add_argument("--data-dir",type=Path,default=Path("data"))
    parser.add_argument("--corrected-dir",type=Path,default=Path("segmentation/corrected"))
    parser.add_argument("--out-dir",type=Path)
    parser.add_argument("--cells",type=int,nargs="+",default=list(range(1,9)))
    args=parser.parse_args();p=args.project.resolve()
    def local(path):return path.resolve() if path.is_absolute() else (p/path).resolve()
    data,source=local(args.data_dir),local(args.corrected_dir)
    out=local(args.out_dir) if args.out_dir else p/"features"
    out.mkdir(parents=True,exist_ok=True)
    cells=sorted(set(args.cells))
    if not cells or not set(cells).issubset(set(range(1,9))):parser.error("Cells must be in 1..8")
    policy=json.loads((p/"feature_policy.json").read_text())
    timing=json.loads((p/"timing_policy.json").read_text())
    exclusions=json.loads((p/"analysis_exclusions.json").read_text())
    if policy["cycling_current_magnitude_A"]!=timing["cycling_current_magnitude_A"]:
        raise ValueError("Feature and confirmed timing/current policies disagree")
    windows=pd.read_csv(p/"results/timing_update/primary_window_qc_corrected.csv")
    alignment=pd.read_csv(p/"results/timing_update/carac_alignment_with_corrected_time.csv")
    epochs=pd.read_csv(p/"results/timing_update/timing_epochs.csv")
    schedules=[policy["primary_schedule_source"],*policy["schedule_sensitivities"]]
    windows=windows[windows.cell.isin(cells)&windows.schedule_source.isin(schedules)&windows.K.isin(policy["window_cycles"])]
    windows=windows[~windows.apply(lambda r:excluded(int(r.cell),int(r.carac),exclusions),axis=1)].copy()
    post=[]
    for w in windows[windows.side=="before"].to_dict("records"):
        anchor=int(w["cycle_last"]) if pd.notna(w["cycle_last"]) else np.nan
        row={**w,"side":"after","cycle_first":anchor+1,"cycle_last":anchor+int(w["K"]),
             "sample_start":np.nan,"sample_end":np.nan,"complete_window_detected":pd.notna(anchor)}
        post.append(row)
    windows=pd.concat([windows,pd.DataFrame(post)],ignore_index=True)
    columns=["cycle_idx","sample_start","sample_reversal","sample_end","t_start_corrected_s",
             "t_reversal_corrected_s","t_end_corrected_s","flags_corrected","valid_for_features_corrected"]
    output_rows,cycle_summary,hashes=[],[],[]
    for cell in cells:
        npy=data/f"cleanB{cell}.npy";path=source/f"B{cell}_cycles.parquet"
        if not npy.is_file() or not path.is_file():raise FileNotFoundError(f"B{cell}: need {npy} and {path}")
        v=np.load(npy,mmap_mode="r",allow_pickle=False)
        if v.ndim not in (1,2) or (v.ndim==2 and min(v.shape)!=1):raise ValueError(f"{npy.name}: expected vector")
        v=v.reshape(-1);t=pd.read_parquet(path,columns=columns)
        t["flags_corrected"]=t.flags_corrected.fillna("")
        np.testing.assert_array_equal(t.cycle_idx,np.arange(1,len(t)+1))
        if t.sample_end.max()>=len(v):raise ValueError(f"B{cell}: vector does not match sample bounds")
        ep=epochs[epochs.cell==cell]
        clock=PiecewiseClock(ep[["sample_start","sample_end"]].to_numpy(),
                             timing["base_retained_sample_interval_s"],timing["short_epoch_time_multiplier"])
        cell_windows=windows[windows.cell==cell].copy()
        valid_bounds=[];needed=np.zeros(len(t),dtype=bool)
        for w in cell_windows.itertuples(index=False):
            lo,hi,complete,reasons=planned_window_bounds(w,len(t),alignment)
            if complete:needed[lo:hi]=True
            valid_bounds.append((w,lo,hi,complete,reasons))
        indices=np.flatnonzero(needed)
        np.testing.assert_allclose(t.t_start_corrected_s.iloc[indices],clock.at(t.sample_start.iloc[indices]),atol=1e-8)
        np.testing.assert_allclose(t.t_reversal_corrected_s.iloc[indices],clock.at(t.sample_reversal.iloc[indices]),atol=1e-8)
        np.testing.assert_allclose(t.t_end_corrected_s.iloc[indices],clock.at(t.sample_end.iloc[indices]),atol=1e-8)
        for grid in policy["grids"]:
            cache={};failures=Counter()
            for progress,row in enumerate(t.iloc[indices].itertuples(index=False),1):
                number=int(row.cycle_idx)
                base={"cycle_idx":number,"sample_start":int(row.sample_start),"sample_end":int(row.sample_end),
                      "source_flags_corrected":row.flags_corrected,"feature_valid":False,"feature_failure_reason":""}
                if not row.valid_for_features_corrected:
                    base["feature_failure_reason"]="source_cycle_QC_flag"
                else:
                    a,r,b=int(row.sample_start),int(row.sample_reversal),int(row.sample_end)
                    try:
                        found=cycle_features(clock.at(np.arange(a,b+1)),v[a:b+1],float(clock.at(r)),policy,grid)
                        base.update(found);base["feature_valid"]=True
                    except ValueError as error:base["feature_failure_reason"]=str(error)
                if not base["feature_valid"]:failures[base["feature_failure_reason"]]+=1
                cache[number]=base
                if progress%5000==0:print(f"B{cell} {grid}: {progress:,}/{len(indices):,} cycle candidates",flush=True)
            cycle_frame=pd.DataFrame(list(cache.values()))
            cycle_frame.insert(0,"cell",cell);cycle_frame.insert(1,"grid",grid)
            cycle_frame.to_parquet(out/f"cycle_features_B{cell}_{grid}.parquet",index=False)
            cycle_summary.append({"cell":cell,"grid":grid,"n_selected_unique_cycles":len(cache),
                                  "n_feature_valid":int(cycle_frame.feature_valid.sum()),
                                  "failure_counts":dict(failures)})
            for w,lo,hi,complete,reasons in valid_bounds:
                metadata={"cell":cell,"carac":int(w.carac),"schedule_source":w.schedule_source,"K":int(w.K),
                          "grid":grid,"side":w.side,"cycle_first":lo+1 if complete else np.nan,
                          "cycle_last":hi if complete else np.nan,"window_complete_within_characterization_boundaries":complete,
                          "input_time_relation":"BOL_first_cycling_window" if w.carac==1 else ("pre_characterization" if w.side=="before" else "post_characterization_diagnostic_sensitivity"),
                          "is_primary_candidate":w.schedule_source==policy["primary_schedule_source"] and int(w.K)==policy["primary_K"] and grid==policy["primary_grid"] and w.side==("after" if w.carac==1 else "before"),
                          "alignment_status":"declared_count_anchor_unverified" if w.schedule_source==policy["primary_schedule_source"] else "alternative_count_anchor_unverified",
                          "alignment_independently_verified":False,"confirmatory_modeling_ready":False}
                good=[];ordinals=[];nqc=0
                if complete:
                    for number in range(lo+1,hi+1):
                        f=cache[number]
                        if f["source_flags_corrected"]:nqc+=1
                        if not f["feature_valid"]:continue
                        f=f.copy()
                        previous=cache.get(number-1)
                        # Only pair within this input window; no future/post-Carac
                        # sample or preceding out-of-window cycle is admitted.
                        if number>lo+1 and previous and previous["feature_valid"] and previous["sample_end"]==f["sample_start"]:
                            f["discharge_to_charge_Rproxy_Ohm"]=paired_bottom_resistance(previous,f,policy["cycling_current_magnitude_A"])
                        good.append(f);ordinals.append(number)
                    frac=len(good)/int(w.K)
                    okay=frac>=policy["minimum_window_valid_fraction"]
                    if not okay:reasons=[*reasons,"insufficient_valid_cycle_fraction"]
                    part=t.iloc[lo:hi]
                    metadata.update(sample_start=int(part.sample_start.iloc[0]),sample_end=int(part.sample_end.iloc[-1]),
                                    cycle_anchor=0 if w.carac==1 else hi,
                                    retained_record_start_s=float(part.t_start_corrected_s.iloc[0]),
                                    retained_record_end_s=float(part.t_end_corrected_s.iloc[-1]))
                else:frac=0.;okay=False
                metadata.update(n_cycles_QC_flagged=nqc,n_cycles_feature_valid=len(good),valid_cycle_fraction=frac,
                                features_pass_window_QC=okay,feature_blocking_reasons=";".join(reasons))
                for name in ["_peak_time_from_detected_reversal_s","_switch_bracket_width_s","_Rproxy_time_bracket_lower_Ohm","_Rproxy_time_bracket_upper_Ohm"]:
                    metadata["diagnostic_median"+name]=float(np.median([f[name] for f in good])) if good else np.nan
                aggregates=aggregate_cycle_features(good,ordinals)
                if not okay:
                    for key in aggregates:
                        if key.startswith("f__"):aggregates[key]=np.nan
                output_rows.append({**metadata,**aggregates})
            print(f"B{cell} {grid}: {len(cache):,} unique cycles processed; {sum(failures.values()):,} excluded by documented QC/fit rules",flush=True)
        hashes.append({"cell":cell,"voltage_path":str(npy),"n_samples":len(v),"cycle_table_sha256":hashlib.sha256(path.read_bytes()).hexdigest()})
        del t,v,cache,cycle_frame
    base=pd.DataFrame(output_rows)
    averaged=[]
    for _,pair in base[base.carac!=1].groupby(["cell","carac","schedule_source","K","grid"]):
        before=pair[pair.side=="before"].iloc[0];after=pair[pair.side=="after"].iloc[0]
        row=before.to_dict();okay=bool(before.features_pass_window_QC and after.features_pass_window_QC)
        row.update(side="before_after_mean",input_time_relation="pre_and_post_characterization_diagnostic_sensitivity",
                   is_primary_candidate=False,features_pass_window_QC=okay,
                   window_complete_within_characterization_boundaries=bool(before.window_complete_within_characterization_boundaries and after.window_complete_within_characterization_boundaries),
                   feature_blocking_reasons="" if okay else "before_or_after_component_ineligible",
                   aggregation_definition="Mean of the two window feature statistics; IQR is not a pooled IQR",
                   n_cycles_feature_valid=int(before.n_cycles_feature_valid+after.n_cycles_feature_valid),
                   n_cycles_QC_flagged=int(before.n_cycles_QC_flagged+after.n_cycles_QC_flagged),
                   valid_cycle_fraction=float((before.valid_cycle_fraction+after.valid_cycle_fraction)/2),
                   cycle_first_before=before.cycle_first,cycle_last_before=before.cycle_last,
                   cycle_first_after=after.cycle_first,cycle_last_after=after.cycle_last,
                   cycle_first=np.nan,cycle_last=np.nan,sample_start=np.nan,sample_end=np.nan,
                   retained_record_start_s=np.nan,retained_record_end_s=np.nan)
        for name in row:
            if name.startswith("f__") or name.startswith("diagnostic_"):
                row[name]=float((before[name]+after[name])/2) if okay and pd.notna(before[name]) and pd.notna(after[name]) else np.nan
            elif name.startswith("n__"):row[name]=int(before[name]+after[name])
        averaged.append(row)
    frame=pd.concat([base,pd.DataFrame(averaged)],ignore_index=True).sort_values(["cell","carac","schedule_source","K","grid","side"])
    assert not frame.carac.isin(exclusions["global_caracs"]).any()
    for cell,caracs in exclusions["cell_caracs"].items():assert not ((frame.cell==int(cell))&frame.carac.isin(caracs)).any()
    assert not frame.duplicated(["cell","carac","schedule_source","K","grid","side"]).any()
    primary=frame[frame.is_primary_candidate].copy()
    expected_primary=len(windows[(windows.schedule_source==policy["primary_schedule_source"])&(windows.K==policy["primary_K"])][["cell","carac"]].drop_duplicates())
    assert len(primary)==expected_primary,"Primary candidate count does not match the policy-filtered saved coverage"
    made=[]
    for name,table in [("features_window_level.csv",frame),("primary_feature_candidates.csv",primary),
                       ("window_variant_manifest.csv",frame[[x for x in frame if not x.startswith(("f__","n__"))]])]:
        target=out/name;table.to_csv(target,index=False);made.append(target)
    contexts=[x for x in frame if not x.startswith(("f__","n__"))]
    target=out/"window_context_and_QC.csv";frame[contexts].to_csv(target,index=False);made.append(target)
    dictionary=[]
    for name,units in FEATURE_UNITS.items():
        for statistic in policy["aggregate_statistics"]:
            suffix={"median":"median","IQR":"IQR","two_half_trend_per_cycle":"trend_per_cycle"}[statistic]
            dictionary.append({"column":f"f__{name}__{suffix}","cycle_feature":name,"statistic":statistic,
                               "units":units+" per cycle" if suffix=="trend_per_cycle" else units,
                               "compact_initial_model_input":name in COMPACT_MEDIAN_FEATURES and suffix=="median"})
    target=out/"feature_dictionary.csv";pd.DataFrame(dictionary).to_csv(target,index=False);made.append(target)
    coverage=[]
    for feature in [c for c in frame if c.startswith("f__")]:
        coverage.append({"feature":feature,"n_primary_candidates":len(primary),
                         "n_finite_primary":int(np.isfinite(primary[feature]).sum()),
                         "n_finite_all_variants":int(np.isfinite(frame[feature]).sum())})
    target=out/"feature_coverage.csv";pd.DataFrame(coverage).to_csv(target,index=False);made.append(target)
    # Descriptive feature/QC figures only; no target correlations are screened.
    fig,axes=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    for ax,name in zip(axes.flat,["charge_Ctd_F","charge_to_discharge_Rproxy_Ohm","near_peak_Cdiff_1s_F","energy_efficiency_proxy"]):
        column=f"f__{name}__median"
        for cell,part in primary.groupby("cell"):
            ax.plot(part.carac,part[column],".-",label=f"B{cell}",ms=4,lw=.8)
        ax.set(title=name,xlabel="Characterization label",ylabel=FEATURE_UNITS[name]);ax.grid(alpha=.2)
    axes.flat[0].legend(ncol=4,fontsize=8)
    fig.suptitle("Exploratory feature candidates: declared count anchors, common 1 s grid")
    target=out/"primary_feature_diagnostics.png";fig.savefig(target,dpi=130);plt.close(fig);made.append(target)
    qa={"cells_processed":cells,"full_eight_cell_run":cells==list(range(1,9)),"n_window_variants":len(frame),
        "n_primary_candidates":len(primary),"n_primary_pass_window_QC":int(primary.features_pass_window_QC.sum()),
        "n_independent_cell_carac_labels":len(frame[["cell","carac"]].drop_duplicates()),
        "production_EIS_fitting_or_bootstrap_repeated":False,"raw_segmentation_repeated":False,
        "supervised_selection_scaling_imputation_or_models_fitted":False,"alignment_independently_verified":False,
        "source_policy":policy,"exclusions":exclusions,"per_cell_grid_cycle_summary":cycle_summary,
        "input_cycle_tables":hashes,
        "code_sha256":{name:hashlib.sha256((p/"src"/name).read_bytes()).hexdigest() for name in ["features.py","phase4_features.py","timebase_correction.py"]},
        "interpretation":"Stop at Checkpoint 3 feature review. Variants share labels and must stay together in any future split. Do not use context/QC/count columns as voltage-only model features.",
        "cycle_feature_parquet":"Kept locally; omitted from return ZIP because reproducible"}
    target=out/"feature_verification.json";target.write_text(json.dumps(qa,indent=2)+"\n");made.append(target)
    target=out/"README.txt"
    target.write_text("Exploratory features from corrected cycling samples. Return this compact ZIP for Checkpoint 3 review. Primary candidates use declared XLSX anchors, K=500 and common_1s; MATLAB/native/K/post/mean alternatives are sensitivity variants of the same labels. Post and before-after windows use post-label inputs and cannot support an online pre-characterization claim. Windows crossing the next characterization (including excluded C9) are rejected. Mean vectors average the two window statistics, not pooled cycle IQRs. Only f__ columns are physical feature candidates; n__, context and QC columns must not enter a voltage-only model. Missing bins are not imputed. Known BOL labels must not be scored as predictions in calibrated models. Raw measured voltages, cycle tables, EIS targets and bootstrap outputs were not changed. No predictive model or global supervised screen has been fitted.\n");made.append(target)
    archive=out.with_suffix(".zip") if args.out_dir else p/"results/checkpoint3_features.zip"
    archive.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED) as z:
        for path in made:z.write(path,path.name)
    print(f"Return: {archive}",flush=True)
    print(f"Primary candidates: {len(primary)}; pass window QC: {int(primary.features_pass_window_QC.sum())}; models fitted: 0",flush=True)


if __name__=="__main__":main()
