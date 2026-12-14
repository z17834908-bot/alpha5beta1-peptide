"""Build paired read-only diagnostics after frozen equal-relaxation evaluation."""
import argparse
import csv
import json
from pathlib import Path
import statistics

from audit_a5b1_restraint_metal import dump, sha
from a5b1_reference_ranking_check import read


def comparison_plot(root, rows):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    figure = make_subplots(rows=1, cols=2, subplot_titles=(
        '调整前后：点在对角线下方，表示位置更接近实验结构',
        '最终排名：靠前的结构是否达标'))
    limit = max(max(r['initial_core_RMSD_A'], r['final_core_RMSD_A']) for r in rows) * 1.05
    for passed, name, color in [(True, '本轮达到原联合门槛', '#0072B2'),
                                 (False, '本轮未达标', '#999999')]:
        group = [r for r in rows if r['final_joint_passed'] == passed]
        hover = [[r['file'], r['chosen_branch'], r['final_EM_rank'], r['final_EM'],
                  r['initial_joint_passed']] for r in group]
        shared = dict(mode='markers', name=name, legendgroup=name, customdata=hover,
            marker=dict(color=color, size=7, opacity=.8),
            hovertemplate='%{customdata[0]} / %{customdata[1]}<br>最终名次：%{customdata[2]}<br>最终分数：%{customdata[3]:.3f}<br>起点是否达标：%{customdata[4]}<br>最终偏差：%{y:.3f} 埃<extra></extra>')
        figure.add_trace(go.Scatter(x=[r['initial_core_RMSD_A'] for r in group],
            y=[r['final_core_RMSD_A'] for r in group], **shared), row=1, col=1)
        figure.add_trace(go.Scatter(x=[r['final_EM_rank'] for r in group],
            y=[r['final_core_RMSD_A'] for r in group], showlegend=False, **shared), row=1, col=2)
    figure.add_shape(type='line', x0=0, x1=limit, y0=0, y1=limit,
                     line=dict(color='#555555', dash='dot'), row=1, col=1)
    for col in (1, 2):
        figure.add_hline(y=2.5, line_dash='dash', line_color='#D55E00', row=1, col=col)
    first = rows[0]
    for col, x in [(1, first['initial_core_RMSD_A']), (2, 1)]:
        figure.add_trace(go.Scatter(x=[x], y=[first['final_core_RMSD_A']], mode='markers',
            name='评分第一名', legendgroup='first', showlegend=col == 1,
            marker=dict(symbol='star', color='#D55E00', size=15, line=dict(color='black', width=1)),
            hovertemplate=first['file']+'<br>最终偏差：%{y:.3f} 埃<extra>评分第一名</extra>'), row=1, col=col)
    figure.update_xaxes(title_text='调整前的核心骨架偏差 / 埃', range=[0, limit], row=1, col=1)
    figure.update_xaxes(title_text='最终分数名次（越小越靠前）', range=[0, 200], row=1, col=2)
    figure.update_yaxes(title_text='调整后的核心骨架偏差 / 埃', range=[0, limit])
    figure.update_layout(template='plotly_white', height=620,
        title='4WK2：199个起点获得相同局部调整后的结果',
        font=dict(family='Microsoft YaHei, Arial, sans-serif', size=13),
        legend=dict(orientation='h', y=-.18), margin=dict(t=100, b=120))
    note = ('<p style="font-family:Microsoft YaHei,sans-serif">每个点代表一个起点按固定分数选中的氧分支。'
            '蓝点按全部原条件达标；虚线只表示2.5埃骨架门槛。'
            '4WK2已用于方法开发，这张图不表示独立验证通过。可悬停查看名称，拖动缩放，双击恢复。</p>')
    html = figure.to_html(full_html=True, include_plotlyjs=True,
                          config=dict(displaylogo=False, responsive=True))
    (root / 'pose_comparison.html').write_text(html.replace('</body>', note+'</body>'), encoding='utf-8')


def summarize(root):
    parent = root.parent / 'a5b1-coverage-repair-20261115'
    poses = {r['file']: r for r in read(root / 'poses.json')}
    initial = {r['file']: r for r in read(parent / 'postselection_start_coverage.json')}
    previous_scores = read(parent / 'score_results.json')
    raw_by_branch = {(r['file'], r['branch']): r for r in previous_scores}
    raw_best = sorted([min((r for r in previous_scores if r['file'] == name),
                          key=lambda r: (r['score'], r['branch'])) for name in poses],
                      key=lambda r: (r['score'], r['file']))
    raw_ranks = {r['file']: i for i, r in enumerate(raw_best, 1)}
    refined = {(r['file'], r['branch']): r for r in read(root / 'refine_results.json')}
    selected = read(root / 'all_selected_metrics.json')
    summary = read(root / 'summary.json')
    rows = []
    for rank, metric in enumerate(selected, 1):
        name = metric['file']
        key = name, metric['branch']
        before = initial[name]
        raw = raw_by_branch[key]
        after = refined[key]
        rows.append(dict(file=name, arm=poses[name]['arm'], chosen_branch=metric['branch'],
            raw_EM_rank=raw_ranks[name], final_EM_rank=rank,
            chosen_branch_raw_EM=raw['score'], final_EM=after['score'],
            raw_vdw=raw['score_components']['vdw'], final_vdw=after['score_components']['vdw'],
            initial_core_RMSD_A=before['core_RMSD_A'], final_core_RMSD_A=metric['core_RMSD_A'],
            initial_contacts=before['contacts_recovered'], final_contacts=metric['contacts_recovered'],
            initial_joint_passed=before['joint_passed'], final_joint_passed=metric['joint_passed'],
            initial_Asp_Mg_A=before['Asp_Mg_A'], final_Asp_Mg_A=metric['Asp_Mg_A'],
            local_ligand_heavy_RMSD_A=after['coordinate_change']['ligand_heavy_RMSD_A'],
            soft_geometry_violation_count=len(metric['soft_geometry_violations'])))
    with (root / 'paired_initial_final.csv').open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    comparison_plot(root, rows)
    passing_before = [r for r in rows if r['initial_joint_passed']]
    newly_passing = [r for r in rows if not r['initial_joint_passed'] and r['final_joint_passed']]
    lost = [r for r in rows if r['initial_joint_passed'] and not r['final_joint_passed']]
    arm_counts = []
    for arm in ('sidechain_only', 'backbone_and_sidechain'):
        arm_rows = [r for r in rows if r['arm'] == arm]
        arm_counts.append(dict(arm=arm, starts=len(arm_rows), initial_pass=sum(r['initial_joint_passed'] for r in arm_rows),
                               final_pass=sum(r['final_joint_passed'] for r in arm_rows)))
    dump(root / 'paired_diagnostic.json', dict(
        role='Descriptive paired diagnosis after ranking; no new selections or fitted weights',
        first=rows[0], first_acceptable=next((r for r in rows if r['final_joint_passed']), None),
        initially_acceptable_count=len(passing_before), initially_acceptable_lost_count=len(lost),
        initially_unacceptable_now_acceptable_count=len(newly_passing),
        arm_counts=arm_counts,
        initially_acceptable_chosen_branch_vdw_before_median=statistics.median(r['raw_vdw'] for r in passing_before),
        initially_acceptable_chosen_branch_vdw_after_median=statistics.median(r['final_vdw'] for r in passing_before),
        initially_acceptable_fates=passing_before,
        final_RMSD_min_A=min(r['final_core_RMSD_A'] for r in rows),
        final_soft_geometry_all_satisfied_count=sum(r['soft_geometry_violation_count'] == 0 for r in rows),
        source_sha256={name: sha(root / name) for name in ('summary.json', 'refine_results.json', 'frozen_final_selection.json')},
        new_computations=0, candidate_rank_updated=False))
    previous = read(parent / 'candidate_status.json')
    dump(root / 'candidate_status.json', dict(
        previous_candidate_status_retained_without_reordering=previous['previous_candidate_status_retained_without_reordering'],
        source=str(parent / 'candidate_status.json'), source_sha256=sha(parent / 'candidate_status.json'),
        reference_round=dict(reference='4WK2 equal relaxation before ranking',
            score_first_joint_passed=summary['score_top1_joint_passed'],
            selected_all_joint_pass_count=summary['selected_all_joint_pass_count'],
            independent_validation_passed=False),
        new_candidate_runs=0, candidate_rank_updated=False, candidate_ranking_approved=False,
        retained_original_sequence_count=9, retained_historical_chain_count=18))
    print(json.dumps(dict(initially_acceptable_retained=len(passing_before)-len(lost),
                         newly_acceptable=len(newly_passing), arm_counts=arm_counts), indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    summarize(parser.parse_args().root)
