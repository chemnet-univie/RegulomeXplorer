"""Defines the main Dash application layout for the RegulomeXplorer app.

This module provides a factory function that constructs the top-level HTML
layout, including tabs for data selection, proteome tables, extreme cases,
volcano plots, and regulome views.
"""

from dash import dcc, html, dash_table
import apps.ui.ui_ids as ui_ids
import uuid

def create_main_layout(treatment_scheme_ui_list, regulome_names, regulome_layouts, version: str = ''):
    """Creates and returns the main Dash layout for the RegulomeXplorer application.

    Builds a tabbed interface containing a data selector, a proteome table with
    download support, an extremes table, volcano plots with per-fraction search
    and download controls, and a regulome viewer with a dropdown to switch
    between named regulome views.

    Args:
        treatment_scheme_ui_list: List of option dicts for the treatment-scheme
            dropdown, each with 'label' and 'value' keys.
        regulome_names: List of display names for the available regulomes; used
            to populate the regulome selector dropdown.
        regulome_layouts: List of Dash component trees, one per regulome, rendered
            inside the Regulomes tab and toggled via the selector dropdown.
        version: Optional version string displayed in the header. When provided
            it is prefixed with 'v' (e.g. 'v1.2.3').

    Returns:
        A Dash html.Div component tree representing the complete application layout.
    """
    session_id = str(uuid.uuid4())
    treatment_scheme_tab = dcc.Tab(
        label='Data selector',
        children=[
            html.Div([
                html.H3('Select Treatment Scheme'),
                dcc.Dropdown(
                    id=ui_ids.treatment_scheme_dropdown,
                    options=treatment_scheme_ui_list,
                    placeholder='Select a Treatment Scheme'
                ),
                html.H3('Select Measurement'),
                dcc.Dropdown(
                    id=ui_ids.measurement_dropdown,
                    placeholder='Select a measurement'
                ),
                dcc.Store(id=ui_ids.load_event_store, data=0)
            ])
        ]
    )

    main_layout = html.Div([
        dcc.Store(data=session_id, id='session-id'),
        dcc.Store(data=-1, id='scheme-id'),
        dcc.Store(data=-1, id='measurement-id'),

        html.Div([
            html.H1(children="RegulomeXplorer", style={'fontFamily': 'Open Sans, sans-serif'}),
            html.H3(id = ui_ids.dataset_label, children=f"Dataset: Please select one...", style={'margin-left': '100px'}),
            html.Span(f'v{version}' if version else '', style={
                'marginLeft': 'auto',
                'fontSize': '1.0rem',
                'color': '#555',
                'alignSelf': 'center',
                'fontFamily': 'Open Sans, sans-serif'
            })
            ],
            style={
                'display': 'flex',
                'justifyContent': 'flex-start',
                'alignItems': 'center'
            }
        ),
        html.Div([  # <-- Wrap inner tabs in a Div
            dcc.Tabs([
                treatment_scheme_tab,
                dcc.Tab(label='Proteome', children=[
                    html.Div([
                        html.Div([
                                html.Div(
                                    'All found proteins',
                                    style={
                                        'width': '100%',
                                        'padding': '20px',
                                        'textAlign': 'left'
                                    }
                                ),
                                html.Div([html.Button("Download TSV", id=ui_ids.proteome_download_btn),
                                        dcc.Download(id=ui_ids.proteome_download)],
                                        style={"margin": "6px 0"})
                            ],
                            style={
                                'display': 'flex',
                                'justifyContent': 'space-between',
                                'alignItems': 'center',
                                'gridArea': 'label_button'
                            }
                        ),
                        html.Div([
                            dcc.Loading(dash_table.DataTable(
                                id=ui_ids.proteome_table,
                                columns=[
                                    {"name": "Row id", "id": "id"},
                                    {"name": "UniProt ID", "id": "UniProtId"},
                                    {"name": "Gene ID", "id": "GeneId"},
                                    {"name": "Cyt sign.", "id": "CytSig"},
                                    {"name": "Cyt Con avg [log2]", "id": "CytCon"},
                                    {"name": "Cyt Trt avg [log2]", "id": "CytTrt"},
                                    {"name": "Cyt delta [log2]", "id": "CytDelta"},
                                    {"name": "Ne sign.", "id": "NeSig"},
                                    {"name": "Ne Con avg [log2]", "id": "NeCon"},
                                    {"name": "Ne Trt avg [log2]", "id": "NeTrt"},
                                    {"name": "Ne delta [log2]", "id": "NeDelta"},
                                ],
                                #data=proteome_data,
                                fixed_rows={"headers": True},
                                style_table={"height": "700px", "overflowY": "auto", "width": "100%"},
                                style_header={"fontWeight": "bold", "border": "1px solid #ccc"},
                                style_cell={
                                    "padding": "6px",
                                    "border": "1px solid #e5e5e5",
                                    "fontFamily": "sans-serif",
                                    "fontSize": "12px",
                                    "whiteSpace": "normal",
                                    "height": "auto",
                                },
                                style_data_conditional=[
                                    {"if": {"row_index": "odd"}, "backgroundColor": "#fafafa"},
                                    # Color "Dir" column green for up, red for down
                                    {
                                        "if": {"column_id": "CytSig", "filter_query": "{CytSig} = 'yes'"},
                                        "color": "green",
                                        "fontWeight": "bold"
                                    },
                                    {
                                        "if": {"column_id": "NeSig", "filter_query": "{NeSig} = 'yes'"},
                                        "color": "green",
                                        "fontWeight": "bold"
                                    },
                                ],
                                page_action="native",
                                sort_action="native",
                                filter_action="native"
                            ))],
                            style={'gridArea': 'table'}
                        ),
                        html.Div(
                            dcc.Graph(
                                id=ui_ids.proteome_values_graph,
                                responsive=True,
                                style={'width': '100%', 'height': '100%'},
                                config={
                                    "toImageButtonOptions": {
                                        "filename": "regulome_plot",
                                        "format": "png",      # 'png', 'svg', 'jpeg', 'webp'
                                        "scale": 4            # DPI multiplier
                                    }
                                }
                            ),
                            style={'gridArea': 'graph', "height": "600px"}
                        )
                    ],
                    style={
                        'display': 'grid',
                        'gridTemplateColumns': '3fr minmax(300px, 1fr)',
                        'gridTemplateRows': 'auto 700px',
                        'gridTemplateAreas': '''
                            "label_button graph"
                            "table        graph"
                        ''',
                        'gap': '20px',
                        'alignItems': 'start',
                        'width': '100%'
                    })
                ]),
                dcc.Tab(label='Extremes', children=[
                    html.Div([
                        html.Div(
                            'Extreme cases:  "0 🠖 Value"   or   "Value 🠖 0"',
                            style={
                                'width': '100%',
                                'padding': '20px',
                                'textAlign': 'left'
                            }
                        ),
                        html.Div([html.Button("Download TSV", id=ui_ids.extremes_download_btn),
                                dcc.Download(id=ui_ids.extremes_download)],
                                style={"margin": "6px 0"})
                        ],
                        style={
                            'display': 'flex',
                            'justifyContent': 'space-between',
                            'alignItems': 'center',
                            'gridArea': 'label_button'
                        }
                    ),
                    dcc.Loading(dash_table.DataTable(
                        id=ui_ids.extremes_table,
                        columns=[
                            {"name": "Row id", "id": "id"},
                            {"name": "UniProt ID", "id": "UniProtId"},
                            {"name": "Gene ID", "id": "GeneId"},
                            {"name": "Location", "id": "Loc"},
                            {"name": "Direction", "id": "Dir"},
                            {"name": "Control avg [log2]", "id": "Con"},
                            {"name": "Treatment avg [log2]", "id": "Trt"},
                            {"name": "Value count", "id": "ValCnt"},
                        ],
                        #data=extremes_data,
                        fixed_rows={"headers": True},
                        style_table={"height": "700px", "overflowY": "auto", "width": "100%"},
                        style_header={"fontWeight": "bold", "border": "1px solid #ccc"},
                        style_cell={
                            "padding": "6px",
                            "border": "1px solid #e5e5e5",
                            "fontFamily": "sans-serif",
                            "fontSize": "12px",
                            "whiteSpace": "normal",
                            "height": "auto",
                        },
                        style_cell_conditional=[
                            {"if": {"column_id": "id"}, "width": "5%"},
                            {"if": {"column_id": "UniProtId"}, "width": "15%"},
                            {"if": {"column_id": "GeneId"}, "width": "15%"},
                            {"if": {"column_id": "Loc"}, "width": "10%", "textAlign": "right"},
                            {"if": {"column_id": "Dir"}, "width": "8%", "textAlign": "right"},
                            {"if": {"column_id": "Con"}, "width": "15%", "textAlign": "right"},
                            {"if": {"column_id": "Trt"}, "width": "15%", "textAlign": "right"},
                            {"if": {"column_id": "ValCnt"}, "textAlign": "right"},
                        ],
                        style_data_conditional=[
                            {"if": {"row_index": "odd"}, "backgroundColor": "#fafafa"},
                            # Color "Dir" column green for up, red for down
                            {
                                "if": {"column_id": "Dir", "filter_query": "{Dir} = '↑'"},
                                "color": "green",
                                "fontWeight": "bold"
                            },
                            {
                                "if": {"column_id": "Dir", "filter_query": "{Dir} = '↓'"},
                                "color": "red",
                                "fontWeight": "bold"
                            },
                        ],
                        page_action="native",
                        sort_action="native",
                        filter_action="native",
                    ))
                ]),
                dcc.Tab(label='Volcano plots', children=[
                    html.Div([
                        dcc.Loading(
                            dcc.Graph(id=ui_ids.volcano_graph,
                                      responsive=True,
                                      style={'width': '100%', 'height': '600px'},
                                      config={
                                        "toImageButtonOptions": {
                                            "filename": "regulome_plot",
                                            "format": "png",      # 'png', 'svg', 'jpeg', 'webp'
                                            "scale": 4            # DPI multiplier
                                            }
                                        }
                                    )
                        ),
                        dcc.Store(id=ui_ids.volcano_search_cyt_query_store, data=''),
                        dcc.Store(id=ui_ids.volcano_search_ne_query_store, data=''),
                        html.Div(
                            [
                                html.Div(
                                    [
                                        html.Label('Search CYT protein/gene', style={'marginBottom': '4px', 'textAlign': 'center', 'width': '200px'}),
                                        html.Div([
                                            dcc.Input(
                                                id=ui_ids.volcano_search_cyt,
                                                type='text',
                                                list=ui_ids.volcano_search_cyt_suggestions,
                                                placeholder='Type protein or gene',
                                                style={'width': '200px'}
                                            ),
                                            html.Button(
                                                'x',
                                                id=ui_ids.volcano_search_cyt_clear_btn,
                                                title='Clear search',
                                                style={'width': '28px', 'height': '32px', 'padding': '0'}
                                            ),
                                        ], style={'display': 'flex', 'alignItems': 'center', 'gap': '6px'}),
                                        html.Datalist(id=ui_ids.volcano_search_cyt_suggestions, children=[]),
                                        html.Button(
                                            "Download CYT data",
                                            id=ui_ids.volcano_download_cyt_btn,
                                            style={'marginTop': '8px', 'width': '236px'}
                                        ),
                                        dcc.Download(id=ui_ids.volcano_download_cyt),
                                    ],
                                    style={'width': '50%', 'display': 'flex', 'flexDirection': 'column', 'alignItems': 'center'}
                                ),
                                html.Div(
                                    [
                                        html.Label('Search NE protein/gene', style={'marginBottom': '4px', 'textAlign': 'center', 'width': '200px'}),
                                        html.Div([
                                            dcc.Input(
                                                id=ui_ids.volcano_search_ne,
                                                type='text',
                                                list=ui_ids.volcano_search_ne_suggestions,
                                                placeholder='Type protein or gene',
                                                style={'width': '200px'}
                                            ),
                                            html.Button(
                                                'x',
                                                id=ui_ids.volcano_search_ne_clear_btn,
                                                title='Clear search',
                                                style={'width': '28px', 'height': '28px', 'padding': '0'}
                                            ),
                                        ], style={'display': 'flex', 'alignItems': 'center', 'gap': '6px'}),
                                        html.Datalist(id=ui_ids.volcano_search_ne_suggestions, children=[]),
                                        html.Button(
                                            "Download NE data",
                                            id=ui_ids.volcano_download_ne_btn,
                                            style={'marginTop': '8px', 'width': '236px'}
                                        ),
                                        dcc.Download(id=ui_ids.volcano_download_ne),
                                    ],
                                    style={'width': '50%', 'display': 'flex', 'flexDirection': 'column', 'alignItems': 'center'}
                                ),
                            ],
                            style={'display': 'flex', 'justifyContent': 'space-between', 'gap': '24px', 'margin': '6px 0 10px 0'}
                        )
                    ])
                ]),
                # --- Regulomes Main Tab ---
                dcc.Tab(id=ui_ids.regulome_tab, label='Regulomes', children=[
                    html.Div([
                        html.Div([
                            html.Span('Regulome', style={'fontWeight': '600'}),
                            dcc.Dropdown(
                                id=ui_ids.regulome_selector_dropdown,
                                options=[{'label': name, 'value': idx} for idx, name in enumerate(regulome_names)],
                                value=0 if len(regulome_names) > 0 else None,
                                clearable=False,
                                searchable=False,
                                style={'width': '260px', 'marginLeft': '8px'}
                            )
                        ], style={'display': 'flex', 'alignItems': 'center', 'margin': '6px 0 2px 0'}),
                        html.Div([
                            html.Div(
                                layout,
                                id={'type': 'regulome-view', 'index': idx},
                                style={'display': 'block' if idx == 0 else 'none'}
                            ) for idx, layout in enumerate(regulome_layouts)
                        ], style={'width': '100%'})
                    ], style={'width': '100%'}
                    )
                ])
            ], className="tab-container", style={'maxWidth': '100vw', "minWidth": "800px", 'margin-bottom': '0px'})
        ])
    ])

    return main_layout
