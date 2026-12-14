"""Time-domain proxy features using physical sample time, without EIS inputs.

Resistance features are effective reversal proxies. Ctd is a time-domain
capacitance proxy, distinct from the ECM's CPE coefficients. A common 1 s
grid sensitivity discards finer temporal detail; interpolation does not
restore an unobserved transient.
"""
from __future__ import annotations
import numpy as np


FEATURE_UNITS = {
    "charge_Ctd_F": "F", "discharge_Ctd_F": "F",
    "charge_slope_V_per_s": "V/s", "discharge_slope_V_per_s": "V/s",
    "charge_curvature_V_per_s2": "V/s^2", "discharge_curvature_V_per_s2": "V/s^2",
    "charge_to_discharge_Rproxy_Ohm": "Ohm", "discharge_to_charge_Rproxy_Ohm": "Ohm",
    "sampled_reversal_step_V": "V",
    "peak_voltage_V": "V", "peak_voltage_1s_back_V": "V", "peak_voltage_2s_back_V": "V",
    "near_peak_Cdiff_1s_F": "F", "post_reversal_residual_1s_V": "V",
    "post_reversal_residual_2s_V": "V", "slope_asymmetry_ratio": "dimensionless",
    "Vmin_V": "V", "Vmax_V": "V", "swing_V": "V",
    "charge_duration_s": "s", "discharge_duration_s": "s",
    "energy_efficiency_proxy": "dimensionless",
    **{f"charge_Cbin_{name}_F": "F" for name in ["2p6", "2p7", "3p4", "3p5"]},
}

COMPACT_MEDIAN_FEATURES = [
    "charge_Ctd_F", "discharge_Ctd_F", "charge_to_discharge_Rproxy_Ohm",
    "discharge_to_charge_Rproxy_Ohm", "charge_curvature_V_per_s2",
    "discharge_curvature_V_per_s2", "near_peak_Cdiff_1s_F",
    "post_reversal_residual_1s_V", "slope_asymmetry_ratio",
]


def _fit_half(t, v, first, last, margin, minimum_points):
    mask = (t >= first+margin-1e-9)&(t <= last-margin+1e-9)
    x, y = t[mask], v[mask]
    if len(x)<minimum_points or not np.isfinite(y).all():
        raise ValueError("too_few_finite_interior_points")
    center = float(x.mean());scale=float(np.ptp(x)/2)
    if scale<=0:raise ValueError("zero_time_span")
    u=(x-center)/scale
    slope=float(np.dot(u,y-y.mean())/np.dot(u,u)/scale)
    quadratic=np.linalg.lstsq(np.column_stack([np.ones(len(u)),u,u*u]),y,rcond=None)[0]
    return {"slope":slope,"curvature":float(quadratic[2]/scale**2),
            "center":center,"mean_voltage":float(y.mean()),"t":x,"v":y}


def _predict(fit, at):
    return fit["mean_voltage"]+fit["slope"]*(at-fit["center"])


def cycle_features(times, voltage, reversal_time, policy, grid="native"):
    """Return one complete cycle's proxy features and private pairing fields.

    Input is the inclusive sample slice start..end; timestamps must be strictly
    increasing. The supplied reversal time remains the detector's time. Peak
    lookbacks use the raw maximum near the detector's reversal. Regression
    segments exclude the observed switch bracket; the median-3 detector can
    lead the raw turn by a sample. Common-grid regression retains raw turn
    markers. Shared endpoints are never counted as extra seconds.
    """
    t=np.asarray(times,dtype=float);v=np.asarray(voltage,dtype=float)
    if t.ndim!=1 or len(t)!=len(v) or len(t)<3 or not np.isfinite(v).all() or not np.isfinite(t).all():
        raise ValueError("invalid_cycle_samples")
    if not (np.diff(t)>0).all():raise ValueError("unordered_sample_times")
    # Center times before regression to avoid loss of precision in long records.
    absolute_start=float(t[0]);tr=float(reversal_time)-absolute_start
    t=t-absolute_start
    if not 0<tr<t[-1]:raise ValueError("reversal_outside_cycle")
    native_dts=np.diff(t);raw_t=t.copy();raw_v=v.copy();detected_tr=tr
    search=float(policy["raw_turn_search_half_width_s"])
    near=np.flatnonzero(np.abs(raw_t-detected_tr)<=search+1e-9)
    peak=int(near[np.argmax(raw_v[near])])
    if peak>=len(raw_t)-1:raise ValueError("no_sample_after_raw_peak")
    left,right=float(raw_t[peak]),float(raw_t[peak+1])
    if raw_v[peak+1]>raw_v[peak]:raise ValueError("raw_peak_does_not_bracket_downturn")
    early=np.flatnonzero(raw_t<=min(search,left)+1e-9)
    bottom=int(early[np.argmin(raw_v[early])])
    if bottom>=peak:raise ValueError("no_charging_segment_after_raw_minimum")
    start_turn=float(raw_t[bottom]);start_right=float(raw_t[bottom+1])
    midpoint=(left+right)/2;start_midpoint=(start_turn+start_right)/2
    if grid=="common_1s":
        regular=np.arange(0.,t[-1]+1e-9,1.)
        t_new=np.unique(np.r_[regular,t[-1]])
        v=np.interp(t_new,t,v);t=t_new
    elif grid!="native":raise ValueError("unknown_feature_grid")
    margin=policy["half_cycle_fit_margin_s"];minimum=policy["minimum_interior_fit_points"]
    charge=_fit_half(t,v,start_turn,left,margin,minimum)
    discharge=_fit_half(t,v,right,float(t[-1]),margin,minimum)
    if charge["slope"]<=1e-8 or discharge["slope"]>=-1e-8:
        raise ValueError("unexpected_charge_discharge_slope_direction")
    current=float(policy["cycling_current_magnitude_A"])
    if current<=0:raise ValueError("current_must_be_positive_magnitude")
    tp=left;vp=float(raw_v[peak])
    def interpolate(at):
        return float(np.interp(at,t,v)) if 0<=at<=t[-1] else np.nan
    def raw_interpolate(at):return float(np.interp(at,raw_t,raw_v)) if 0<=at<=raw_t[-1] else np.nan
    previous_1,previous_2=raw_interpolate(tp-1.),raw_interpolate(tp-2.)
    dv=vp-previous_1
    # Integrate elapsed sample intervals; the reversal boundary is inserted
    # only as an integration endpoint, never as an extra interval.
    def integrate(first,last):
        points=np.unique(np.r_[first,t[(t>first)&(t<last)],last])
        vv=np.interp(points,t,v)
        method=getattr(np,"trapezoid",None) or np.trapz
        return float(method(vv,points))
    ec,ed=integrate(0.,tr),integrate(tr,float(t[-1]))
    step=float(raw_v[peak+1]-raw_v[peak])
    drop_left=(_predict(charge,left)-_predict(discharge,left))/(2*current)
    drop_right=(_predict(charge,right)-_predict(discharge,right))/(2*current)
    result={"charge_Ctd_F":current/charge["slope"],"discharge_Ctd_F":-current/discharge["slope"],
            "charge_slope_V_per_s":charge["slope"],"discharge_slope_V_per_s":discharge["slope"],
            "charge_curvature_V_per_s2":charge["curvature"],"discharge_curvature_V_per_s2":discharge["curvature"],
            "charge_to_discharge_Rproxy_Ohm":abs(_predict(charge,midpoint)-_predict(discharge,midpoint))/(2*current),
            "discharge_to_charge_Rproxy_Ohm":np.nan,
            "sampled_reversal_step_V":step,"peak_voltage_V":vp,
            "peak_voltage_1s_back_V":previous_1,"peak_voltage_2s_back_V":previous_2,
            "near_peak_Cdiff_1s_F":current/dv if np.isfinite(dv) and dv>1e-8 else np.nan,
            "post_reversal_residual_1s_V":interpolate(right+1.)-_predict(discharge,right+1.) if right+1.<=t[-1] else np.nan,
            "post_reversal_residual_2s_V":interpolate(right+2.)-_predict(discharge,right+2.) if right+2.<=t[-1] else np.nan,
            "slope_asymmetry_ratio":charge["slope"]/(-discharge["slope"]),
            "Vmin_V":float(v.min()),"Vmax_V":float(v.max()),"swing_V":float(np.ptp(v)),
            "charge_duration_s":tr,"discharge_duration_s":float(t[-1]-tr),
            "energy_efficiency_proxy":ed/ec if ec>0 else np.nan,
            "_charge_prediction_at_start_V":_predict(charge,start_midpoint),
            "_discharge_prediction_at_end_V":_predict(discharge,float(t[-1])),
            "_charge_switch_midpoint_absolute_s":absolute_start+start_midpoint,
            "_discharge_observation_end_absolute_s":absolute_start+float(t[-1]),
            "_discharge_fit_slope_V_per_s":discharge["slope"],
            "_peak_time_from_detected_reversal_s":left-detected_tr,
            "_switch_bracket_width_s":right-left,
            "_Rproxy_time_bracket_lower_Ohm":0. if drop_left*drop_right<=0 else min(abs(drop_left),abs(drop_right)),
            "_Rproxy_time_bracket_upper_Ohm":max(abs(drop_left),abs(drop_right)),
            "_native_dt_min_s":float(native_dts.min()),"_native_dt_max_s":float(native_dts.max())}
    for center in policy["voltage_bin_centres_V"]:
        name=str(float(center)).replace('.','p');width=policy["voltage_bin_width_V"]
        mask=np.abs(charge["v"]-center)<=width/2
        x,y=charge["t"][mask],charge["v"][mask]
        value=np.nan
        if len(x)>=3 and np.ptp(y)>=.02:
            dx=x-x.mean();slope=float(np.dot(dx,y-y.mean())/np.dot(dx,dx))
            if slope>1e-8:value=current/slope
        result[f"charge_Cbin_{name}_F"]=value
    return result


def paired_bottom_resistance(previous,current,current_A=100.):
    """Extrapolated bottom reversal using two adjacent valid input cycles."""
    end=previous["_discharge_prediction_at_end_V"]
    if "_charge_switch_midpoint_absolute_s" in current:
        end+=previous["_discharge_fit_slope_V_per_s"]*(current["_charge_switch_midpoint_absolute_s"]-previous["_discharge_observation_end_absolute_s"])
    return abs(current["_charge_prediction_at_start_V"]-end)/(2*current_A)


def aggregate_cycle_features(values,cycle_indices):
    """Median/IQR and a robust two-half trend per detected cycle ordinal.

    This uses relative position within a window, not its absolute age. Missing
    voltage-bin values stay missing and have explicit contributing counts.
    """
    result={}
    indices=np.asarray(cycle_indices,dtype=float)
    for feature in FEATURE_UNITS:
        numbers=np.asarray([r.get(feature,np.nan) for r in values],dtype=float)
        finite=np.isfinite(numbers);x,y=indices[finite],numbers[finite]
        median=iqr=trend=np.nan
        if len(y):
            median=float(np.median(y));iqr=float(np.quantile(y,.75)-np.quantile(y,.25))
        if len(y)>=4:
            split=len(y)//2;span=float(np.median(x[split:])-np.median(x[:split]))
            if span>0:trend=float((np.median(y[split:])-np.median(y[:split]))/span)
        result[f"f__{feature}__median"]=median
        result[f"f__{feature}__IQR"]=iqr
        result[f"f__{feature}__trend_per_cycle"]=trend
        result[f"n__{feature}"]=int(finite.sum())
    return result
