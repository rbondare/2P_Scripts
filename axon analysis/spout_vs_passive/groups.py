"""Which recordings are compared, and why each is in or out  (axon analysis/spout_vs_passive)

SCOPE      2026-10-30 onwards (water restricted; the user's rule 2026-12-09), RB24 only: RB22 has no recording after 10-29 and RB23 no passive (no spout) one,
           so only RB24 has both contexts.
CONDITION  from the recordings database (sessions.csv), never guessed:
             task     spout = yes (lickData has finite entries)          = engaged: licks and collects water
             passive  passive square, spout = no                         = disengaged, same square as the task
             visual   open-loop visual (flash, loom, bar, grey), no spout = disengaged, no square; kept as a second no-spout reference
Z: is only read.
"""
import os, sys, csv
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(AX, 'paper'))
import paper_common as pc
import sbf
import sets as SS

FIRST = '261030'
MOUSE = 'RB24'
COND_LABEL = {'task': 'spout, lick task', 'passive': 'no spout, passive square', 'visual': 'no spout, visual stimuli'}
# decided from the recording notes / earlier checks, not from any axon result of this study
NO_BEHAVIOUR = {'AnimalRB24_261112_1408': '11 % of the camera frames were lost: behaviour cannot be timed (state_by_field/running.py)'}
PARTIAL = {'AnimalRB24_261112_1408': 'suite2p traces cover only the first 56 % of the recording'}
FIVE_PLANE = ('AnimalRB24_261104_1651', 'AnimalRB24_261104_1640')


def date(name): return name.split('_')[-2]


def condition(row):
    if str(row.get('spout', '')).strip().lower() == 'yes': return 'task'
    t = str(row.get('task_type', '')).strip().lower()
    if t == 'passive square': return 'passive'
    if t == 'open-loop visual': return 'visual'
    return None


def pool_flag(name):
    return (SS._table(os.path.join(SS.DB, 'notes.csv')).get(name, {}).get('pool') or '').strip().lower() or '-'


def table():
    """-> list of dicts (name, date, cond, pool, minutes, planes, usable (axons), behaviour_ok, notes), RB24 from FIRST on with the files an analysis needs"""
    out = []
    for s, r in sorted(SS.sessions_table().items(), key=lambda kv: kv[0].split('_')[-2:]):
        if not s.startswith('Animal' + MOUSE + '_') or date(s) < FIRST: continue
        c = condition(r)
        if c is None: continue
        try: sbf.xs_vars(s, ['tcam']); has_xs = True
        except StopIteration: has_xs = False
        import brightness_qc as bq, paw_motion
        has_f = os.path.isfile(os.path.join(bq.s2p_dir(s), 'F.npy')); has_paw = os.path.isfile(paw_motion.cache_path(s))
        why = []
        if not has_xs: why.append('no behaviour export (xs)')
        if not has_f: why.append('no suite2p traces')
        out.append(dict(name=s, date=date(s), time=s.split('_')[-1], cond=c, pool=pool_flag(s), minutes=float(r.get('minutes') or 0), planes=int(float(r.get('n_planes') or 1)),
                        in_set=not why, behaviour_ok=(has_xs and has_paw and s not in NO_BEHAVIOUR), why_out='; '.join(why),
                        note='; '.join(x for x in (NO_BEHAVIOUR.get(s), PARTIAL.get(s), 'suite2p on the plane sum of 5 planes' if s in FIVE_PLANE else '') if x)))
    return out


def all_names(conds=('task', 'passive', 'visual')):
    return [r['name'] for r in table() if r['in_set'] and r['cond'] in conds]


if __name__ == '__main__':
    for r in table():
        print('%-8s %s %s  %-8s pool %-3s %5.1f min  planes %d  %s %s' % (r['date'], r['time'], r['name'].split('_')[0][6:], r['cond'], r['pool'], r['minutes'], r['planes'],
              'IN ' if r['in_set'] else 'OUT', r['why_out'] or r['note']))
