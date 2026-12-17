"""Do not discard a converged CN because an unmatched phase exhausted search."""
from copy import deepcopy
import math

def limit_status(info):
    if info.get("expanded_window_limit"):
        return "iteration_window_exceeds_limit"
    return f"iteration_limit_{info['limit']}"


def iteration_limit_info(info,converged_cn):
    report=deepcopy(info or {})
    try:stable=float(converged_cn)
    except (ValueError,TypeError):stable=0.
    if not math.isfinite(stable):stable=0.
    phases=report.get('limit_phases',[])
    positive=[p for p in phases if float(p.get('best_candidate_CN',0))>0]
    hit=bool(report.get('hit_limit'))
    report.update(policy='converged_CN_preserved_for_unmatched_phases_v1',
                  converged_CN=stable,positive_unconverged_phases=len(positive),
                  unmatched_limit_phases=len(phases)-len(positive),
                  invalidates_CN=hit and (bool(positive) or stable<=0))
    report['limit_effect']=('positive_unconverged' if positive else
        'unmatched_phases_only' if hit and stable>0 else
        'no_converged_match' if hit else 'none')
    if report.get('expanded_window_limit'):
        report.update(invalidates_CN=True, limit_effect='iteration_window_exceeds_limit')
    else:
        report.pop('expanded_window_limit', None)
    return report
