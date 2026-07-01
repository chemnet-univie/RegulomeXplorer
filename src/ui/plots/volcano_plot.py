"""Module for generating volcano plots from regulome proteomics data.

Provides functions to build side-by-side Plotly volcano plots for the
cytoplasmic and nuclear fractions of a RegulomeData object, including
optional SAM threshold curves and query-based point highlighting.
"""

import math
import numpy as np
from plotly.subplots import make_subplots
import plotly.graph_objects as go

from data_objects.RegulomeData import RegulomeData

def _normalize_query(query: str) -> str:
    """Normalizes a search query string for case-insensitive substring matching.

    Args:
        query: The raw query string to normalize, or None.

    Returns:
        A stripped, lower-cased string, or an empty string if query is None.
    """
    if query is None:
        return ''
    return str(query).strip().lower()


def plot_regulome_volcanos(data: RegulomeData, query_cyt: str = None, query_ne: str = None):
    """Builds a side-by-side volcano plot figure for cytoplasmic and nuclear fractions.

    Iterates over both fractions in the RegulomeData object, plotting each
    protein as a scatter point with log2 fold-change on the x-axis and
    -log10 p-value on the y-axis. Points are colored grey by default, blue
    if significant, and red if they match the supplied search query. SAM
    threshold curves are overlaid when available.

    Args:
        data: RegulomeData object containing cytoplasmic and nuclear fraction
            data, including fold-change values, p-values, significance flags,
            and optional SAM threshold curves.
        query_cyt: Optional search string used to highlight matching proteins
            in the cytoplasmic fraction plot.
        query_ne: Optional search string used to highlight matching proteins
            in the nuclear fraction plot.

    Returns:
        A Plotly Figure with two subplots (cytoplasmic and nuclear), sharing
        the y-axis, with formatted axes and threshold curves where available.
    """
    plot_titles = ['Cytoplasmic fraction', 'Nuclear fraction']
    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, subplot_titles=plot_titles)

    plot_row = 1
    plot_col = 1
    fc_min = 0
    fc_max = 0
    max_fc = 0
    p_value_thres = -np.log10(0.05)
    fc_thres = 0.5
    for plot_name, fraction, query in zip(['cyt', 'ne'], [data.cyt, data.ne], [query_cyt, query_ne]):
        plot_point_labels = []
        plot_x = []
        plot_y = []
        colors = []
        normalized_query = _normalize_query(query)
        i = -1
        for prot_id, gene_id, fc, p_val, sig in zip(data.proteome_proteins, data.proteome_genes, fraction.fc_values, fraction.p_values, fraction.sig_flags):
            i += 1
            if math.isnan(fc) or math.isnan(p_val):
                continue
            log_p_val = -np.log10(p_val)
            point_label = f'{prot_id} ({gene_id})'


            plot_point_labels.append(point_label)
            plot_x.append(fc)
            plot_y.append(log_p_val)

            color = 'lightgrey'
            if sig: # if significant:
                color = '#1f77b4'
            # check if this point needs to be highlighted:
            if normalized_query and normalized_query in point_label.lower():
                color = '#eb5023'

            colors.append(color)

        fc_max = np.max((fc_max, np.max(plot_x)))
        fc_min = np.min((fc_min, np.min(plot_x)))
        max_fc = np.max((fc_max, np.abs(fc_min))) + 0.2
        p_val_max = np.max(plot_y)

        # create the scatter plot
        trace = go.Scatter(x=plot_x, y=plot_y,
                                mode='markers', marker=dict(size=5), marker_color=colors,
                                name=plot_name,
                                hovertext=plot_point_labels)
        fig.add_trace(trace, row=plot_row, col=plot_col)

        # fig.add_hline(y=p_value_thres, line_color='red', line_width=1, line_dash="dash", row=plot_row, col=plot_col) # type: ignore
        # fig.add_vline(x=fc_thres, line_color='red', line_width=1, line_dash="dash", row=plot_row, col=plot_col) # type: ignore
        # fig.add_vline(x=-fc_thres, line_color='red', line_width=1, line_dash="dash", row=plot_row, col=plot_col) # type: ignore
        print(plot_name + ' data count: ' + str(len(plot_x)))

        # update the plot column for next plot:
        plot_col += 1

    # plot hyperbolic threshold curves:
    # do it after plotting scatters to know the max x and y range.
    plot_row = 1
    plot_col = 1
    for c in [data.cyt, data.ne]:
        if c.fc_curve is not None:
            y_curve = -np.log10(c.p_curve)

            fig.add_trace(go.Scatter(x=c.fc_curve, y=y_curve, mode='lines', line=dict(color='orange', width=2), name='SAM Threshold'),
                        row=plot_row, col=plot_col)
            fig.add_trace(go.Scatter(x=-c.fc_curve, y=y_curve, mode='lines', line=dict(color='orange', width=2)),
                        row=plot_row, col=plot_col)

        # update the plot column for next plot:
        plot_col += 1


    fig.update_xaxes(title_text="log2 fold change",
                     range=[-max_fc, max_fc],
                     dtick=1,
                     title_font=dict(size=18),
                     tickfont=dict(size=16))
    fig.update_yaxes(title_text="-log10 p-value",
                     range=[-0.5, 13.5],
                     dtick=1,
                     showticklabels=True,
                     title_font=dict(size=18),
                     tickfont=dict(size=16))
    fig.update_layout(title='Volcano plots', margin=dict(l=50, r=20, t=60, b=60), showlegend=False)
    return fig
