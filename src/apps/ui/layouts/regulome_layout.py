"""Layout builder for the Regulome Explorer tab in the Dash UI.

This module provides a factory function that generates the Dash layout components
for each regulome category, including a regulome bar chart, a range slider, and
a tabbed detail panel with a 2D protein plot and a term protein list.
"""

import sys
import os
from dash import dcc, html

path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if path not in sys.path:
    sys.path.append(path)

from apps.RegulomeExplorer import CAT_DISPL_DICT, CAT_DISPL_DICT2


def create_regulomes_layout() -> tuple[list, list]:
    """Build Dash layout views and display names for all regulome categories.

    Iterates over every category defined in CAT_DISPL_DICT2 and constructs a
    grid-based Dash Div for each one. Each view contains a regulome bar chart
    with a mode dropdown and a download button, a vertical range slider, and a
    tabbed panel with a 2D protein scatter plot and a term-protein list.

    Returns:
        A two-element tuple where the first element is a list of human-readable
        category display names (sourced from CAT_DISPL_DICT) and the second
        element is a list of Dash html.Div components, one per category.
    """
    regulome_views = []
    regulome_names = []

    for category, cat_displ_name in CAT_DISPL_DICT2.items():

        slider_id = f"range-sel-{cat_displ_name}"
        regulome_graph_id = f"reg-graph-{cat_displ_name}"
        prot_graph_id = f"prot-graph-{cat_displ_name}"
        term_details_id = f"list-{cat_displ_name}"
        regulome_mode_selector_id = f"reg_mode_selector-{cat_displ_name}"
        download_terms_btn_id = f"download-terms-btn-{cat_displ_name}"
        download_terms_id = f"download-terms-{cat_displ_name}"

        regulome_names.append(CAT_DISPL_DICT[category])
        regulome_views.append(
            html.Div([
                # --- Regulome Plot ---
                html.Div([
                        dcc.Loading(dcc.Graph(  id=regulome_graph_id,
                                                responsive=True,
                                                style={'height': '700px'},
                                                config={
                                                    "toImageButtonOptions": {
                                                        "filename": "regulome_plot",
                                                        "format": "png",      # 'png', 'svg', 'jpeg', 'webp'
                                                        "scale": 4            # DPI multiplier
                                                    }
                                                }
                                              )),
                        html.Div([
                                html.Div("Mode", style={'textAlign': 'left', 'paddingTop': '0px', 'paddingRight': '6px', 'verticalAlign': 'middle'}),
                                # checkbox to toggle a boolean parameter used in callbacks/figure generation
                                dcc.Dropdown(
                                    id=regulome_mode_selector_id,
                                    options=[{'label': 'Sum', 'value': 'sum'},
                                            {'label': 'Average', 'value':'avg'}],
                                    value='sum',
                                    placeholder='Select regulome display mode',
                                    clearable=False,     # prevent removing selection
                                    searchable=False,    # disable typing/search (optional)
                                    style={'width': '100px'},
                                ),
                                html.Button(
                                    "Download terms",
                                    id=download_terms_btn_id,
                                    style={'marginLeft': '16px'}
                                ),
                                dcc.Download(id=download_terms_id),
                            ],
                            style={'display': 'flex', "alignItems": "center"}
                        ),
                        # html.Div(
                        #     dcc.Checklist(
                        #         id=avg_selector_id,
                        #         options=[{'label': 'Average', 'value': 'avg'},
                        #                 {'label': 'Sum', 'value': 'sum'}],
                        #         value=['sum'],
                        #         inline=True,  # This makes the options appear on the same line
                        #         inputStyle={'marginRight': '6px'}
                        #     ),
                        #     style={'textAlign': 'center', 'marginTop': '8px'}
                        # )
                    ],
                    style={'gridArea': 'reg', 'height': '100%', 'paddingBottom': '6px'}
                ),
                # --- Range slider ---
                html.Div([
                    html.Div(
                        children=[
                            html.Div("Range", style={'textAlign': 'center'}),
                            html.Div("Selector", style={'textAlign': 'center'})
                        ],
                        style={'marginBottom': '6px'}
                    ),
                    dcc.RangeSlider(
                        id=slider_id,
                        min=0,
                        max=100,
                        value=[0, 100],
                        #marks={i: str(i) for i in range(min_count, max_count+1)},
                        vertical=True,
                        tooltip={"placement": "right", "always_visible": True},
                        allowCross=False,
                        updatemode='mouseup')
                    ],
                    style={'gridArea': 'slider', 'marginTop': '50px', 'marginRight': '0px', 'alignItems': 'center'}
                ),

                # --- Tabs Part (Details for on click action) ---
                html.Div(
                    dcc.Tabs([
                        dcc.Tab(label='2D proteins plot', children=[
                            dcc.Loading(dcc.Graph(id=prot_graph_id, responsive=True, style={'width': '100%', 'height': '600px'}))
                        ]),
                        dcc.Tab(label='Term protein list', children=[
                            dcc.Loading(html.Div(
                                id=term_details_id,
                                style={
                                    'width': 'auto',
                                    'overflowY': 'auto',
                                    'verticalAlign': 'top',
                                    'border': '1px solid #ccc',
                                    'paddingLeft': '10px',
                                    'paddingRight': '10px',
                                    'paddingBottom': '10px'
                                }
                            ))
                        ]),
                    ], style={'width': '100%'}),
                    style={'gridArea': 'details', 'height': '100%', 'marginBottom': '6px'}
                )
            ],
            #style={'maxWidth': '100vw', "minWidth": "800px", 'height': '700px', 'display': 'flex'}
            style={
                        'display': 'grid',
                        'gridTemplateColumns': 'minmax(500px, 60fr) 70px 40fr',
                        'gridTemplateRows': '1fr',
                        'gridTemplateAreas': '''
                            "reg    slider  details"
                        ''',
                        'gap': '0px',
                        'alignItems': 'start',
                        'width': '100%'
                    }
            )
        )

    return regulome_names, regulome_views
