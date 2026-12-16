"""Descriptive donor-level baseline table only; no hypothesis tests or models."""
from pathlib import Path
import json
import hashlib
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CODE = ROOT / 'data/processed'
TABLE = ROOT / 'reproduced/tables'
GROUPS = ['Control', 'Stable_IPF', 'Progressive_IPF']
LABELS = ['Control', 'Stable IPF', 'Progressive IPF']


def summarize():
    source = CODE / 'round6_pbmc_donor_metadata.tsv'
    raw = pd.read_csv(source, sep='\t', dtype={'patient_id': str})
    keys = ['gsm', 'disease_group', 'age', 'sex']
    # The two broad-cell-class rows must agree on each donor's metadata.
    agreement = raw.groupby('patient_id')[keys].nunique(dropna=False)
    assert agreement.eq(1).all().all(), 'Conflicting metadata for a donor'
    donors = raw[['patient_id']+keys].drop_duplicates('patient_id').copy()
    assert len(raw) == 76 and len(donors) == 38 and donors.gsm.is_unique
    assert set(donors.disease_group) == set(GROUPS)
    assert set(donors.sex.dropna()) <= {'Female', 'Male'}
    display = {'Characteristic': ['Donors, n', 'Age, years, mean (SD)',
               'Age, years, median (Q1–Q3)', 'Female, n (%)', 'Male, n (%)',
               'Missing age, n', 'Missing sex, n']}
    exact = []
    for group, label in zip(GROUPS, LABELS):
        d = donors.loc[donors.disease_group.eq(group)]
        age = pd.to_numeric(d.age, errors='raise')
        n = len(d)
        female, male = int(d.sex.eq('Female').sum()), int(d.sex.eq('Male').sum())
        mean, sd = age.mean(), age.std(ddof=1)
        q1, median, q3 = age.quantile([.25, .5, .75], interpolation='linear')
        display[label] = [str(n), f'{mean:.1f} ({sd:.1f})', f'{median:.1f} ({q1:.1f}–{q3:.1f})',
                          f'{female} ({100*female/n:.1f})', f'{male} ({100*male/n:.1f})',
                          str(int(age.isna().sum())), str(int(d.sex.isna().sum()))]
        exact.append(dict(disease_group=group, n_donors=n, age_mean=mean, age_sd=sd,
                          age_median=median, age_q1=q1, age_q3=q3, n_female=female,
                          female_percent=100*female/n, n_male=male, male_percent=100*male/n,
                          n_missing_age=int(age.isna().sum()), n_missing_sex=int(d.sex.isna().sum())))
    table = pd.DataFrame(display)
    assert [r['n_donors'] for r in exact] == [13, 13, 12]
    return source, donors, table, exact


def main():
    source, donors, table, exact = summarize()
    table.to_csv(TABLE / 'Supplementary_Table_S2d_discovery_baseline_demographics.tsv', sep='\t', index=False)
    pd.DataFrame(exact).to_csv(TABLE / 'S2d_demographics_full_precision.tsv', sep='\t', index=False)
    donors.to_csv(TABLE / 'S2d_unique_donor_metadata.tsv', sep='\t', index=False)
    lines = ['## Supplementary Table S2d. Baseline demographics of the discovery PBMC cohort.', '',
             '| '+ ' | '.join(table.columns)+' |', '|:--|--:|--:|--:|']
    lines += ['| '+' | '.join(map(str, row))+' |' for row in table.itertuples(index=False, name=None)]
    lines += ['', 'Each donor is counted once after collapsing the two broad-monocyte-class records per donor. '
              'Age is summarized in years; SD is the sample standard deviation (n−1 denominator), and Q1/Q3 '
              'are the 25th/75th percentiles with linear interpolation. Sex percentages use all donors in '
              'the respective group as the denominator. Age and sex were complete; no values were imputed. '
              'Blood was sampled at diagnosis; stable/progressive IPF denotes the original 36-month '
              'survival-defined outcome grouping, not disease severity at sampling. No between-group '
              'hypothesis tests were performed. Source: the archived donor metadata used for age/sex-adjusted analyses.', '']
    (TABLE / 'Supplementary_Table_S2d_discovery_baseline_demographics.md').write_text('\n'.join(lines))
    report = {'source': str(source.relative_to(ROOT)), 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
              'source_rows': 76, 'unique_donors': 38, 'conflicting_donor_metadata': 0,
              'unit': 'donor', 'statistical_tests_performed': False, 'imputation': False, 'summary': exact}
    (ROOT / 'reproduced/qa/BASELINE_DEMOGRAPHICS_QA.json').write_text(json.dumps(report, indent=2)+'\n')
    print(table.to_string(index=False))


if __name__ == '__main__':
    main()
