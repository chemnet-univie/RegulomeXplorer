"""Registers Dash callbacks for the Regulome Explorer UI components.

This module defines and registers all interactive callbacks for the regulome
analysis views, including the regulome figure, protein details plot, term
range slider, term detail table, and TSV download buttons.
"""

import csv
import io
import os
from dash import dcc, Output, Input, State, no_update
import pandas as pd
from apps.ui import ui_ids
from dash import dcc, html, dash_table

from data_objects.RegulomeTerm import RegulomeTerm
from apps.RegulomeExplorer import RegulomeExplorer, CAT_DISPL_DICT2, OUTPUT_FOLDER

def register_regulome_callbacks(app, explorer: RegulomeExplorer):
    """Registers all Dash callbacks for every regulome category.

    Iterates over all regulome categories defined in CAT_DISPL_DICT2 and
    registers a set of callbacks for each category, covering the regulome
    figure, protein plot, term detail list, slider range, and download
    buttons. Callback IDs are constructed dynamically per category to avoid
    conflicts.

    Args:
        app: The Dash application instance to register callbacks on.
        explorer: The RegulomeExplorer instance used to retrieve data and
            create figures.
    """
    # Add callbacks for each regulome: for regulome figure, slider, term list, proteins plot
    # Attention: variables need to be passed as parameters to store them in the callbacks (e.g. category=category)! It would work without that, but then the wrong parameter will be taken mostly.
    for category, cat_displ_name in CAT_DISPL_DICT2.items():
        print(f"Adding callback for category {category}")

        reg_graph_id = f"reg-graph-{cat_displ_name}" # regulome plot
        prot_graph_id = f"prot-graph-{cat_displ_name}" # proteins plot
        term_details_id = f"list-{cat_displ_name}"
        slider_id = f"range-sel-{cat_displ_name}" # term range slider
        regulome_mode_selector_id = f"reg_mode_selector-{cat_displ_name}"

        term_table_id = f"term-table-{cat_displ_name}"
        term_store_id = f"term-store-{cat_displ_name}"
        download_btn_id = f"download-btn-{cat_displ_name}"
        download_id = f"download-{cat_displ_name}"
        download_terms_btn_id = f"download-terms-btn-{cat_displ_name}"
        download_terms_id = f"download-terms-{cat_displ_name}"

        @app.callback(
            Output(slider_id, "min"),
            Output(slider_id, "max"),
            Output(slider_id, "value"),
            Input(ui_ids.measurement_id_store, 'data'),
            State(ui_ids.scheme_id_store, 'data'),
            prevent_initial_call=True
        )
        def update_slider_params(measurement_id, scheme_id, category=category):
            """Updates the range slider bounds based on the loaded regulome dataset.

            Computes the minimum and maximum significant protein counts across
            all terms in the category and sets the slider range and initial
            value accordingly. Falls back to [1, 100] if no data is available.

            Args:
                measurement_id: Identifier of the currently selected measurement.
                scheme_id: Identifier of the currently selected scheme.
                category: The regulome category key for which to update the slider.

            Returns:
                A tuple of (min, max, value) for the slider component, where
                value is a two-element list representing the selected range.
            """
            dataset = explorer.get_regulome_data(scheme_id, measurement_id)
            if dataset is None or category not in dataset.regulomes_datasets:
                return 1, 100, [1,100]
            terms = dataset.regulomes_datasets[category].values()
            if len(terms) == 0:
                return 1, 100, [1,100]

            # Get all protein counts for slider range
            all_counts = [len(term.sig_proteins) for term in terms if len(term.sig_proteins) > 0]
            min_count = min(all_counts)
            max_count = max(all_counts)
            value = [min_count, max_count]
            return min_count, max_count, value


        @app.callback(
            Output(reg_graph_id, "figure"),
            Input(slider_id, "value"),
            Input(regulome_mode_selector_id, "value"),
            State(ui_ids.measurement_id_store, 'data'),
            State(ui_ids.scheme_id_store, 'data'),
            prevent_initial_call=True
        )
        def update_figure_on_range_or_mode_changed(selected_range, regulome_mode, measurement_id, scheme_id, category=category):
            """Redraws the regulome figure when the slider range or display mode changes.

            Retrieves all terms for the category and creates an updated regulome
            plot filtered to the selected protein count range and display mode.
            In debug mode the figure is also written to an HTML file.

            Args:
                selected_range: Two-element list with the minimum and maximum
                    protein count bounds selected on the slider.
                regulome_mode: The display mode selected in the mode selector
                    component.
                measurement_id: Identifier of the currently selected measurement.
                scheme_id: Identifier of the currently selected scheme.
                category: The regulome category key to render.

            Returns:
                A Plotly figure object for the regulome plot, or None if no
                dataset is loaded.
            """
            dataset = explorer.get_regulome_data(scheme_id, measurement_id)
            if dataset is None:
                return None

            terms_dict = dataset.regulomes_datasets[category]
            terms_list = list(terms_dict.values())
            min_selected, max_selected = selected_range
            fig = explorer.create_regulome_figure(category, terms_list, regulome_mode, min_selected, max_selected)
            if __debug__:
                fig.write_html(os.path.join(OUTPUT_FOLDER, f"{dataset.name}-{category}-regulome.html"))
            return fig


        @app.callback(
            Output(term_details_id, "children"),
            Input(reg_graph_id, "clickData"),
            State(ui_ids.measurement_id_store, 'data'),
            State(ui_ids.scheme_id_store, 'data'),
            prevent_initial_call=True
        )
        def update_term_details(clickData, measurement_id, scheme_id, category=category, cat_displ_name=cat_displ_name):
            """Updates the term detail panel when a regulome graph point is clicked.

            Reads the term code from the clicked point's custom data, looks up
            the corresponding RegulomeTerm, and renders a DataTable with the
            significant proteins along with their fold-change values and a TSV
            download button.

            Args:
                clickData: Plotly click-event payload from the regulome graph.
                measurement_id: Identifier of the currently selected measurement.
                scheme_id: Identifier of the currently selected scheme.
                category: The regulome category key for the clicked term.
                cat_displ_name: Display name of the category used for component IDs.

            Returns:
                A list of Dash components containing a heading, download button,
                and DataTable for the selected term, or an empty string if no
                valid point was clicked.
            """
            # Show nothing if not clicked
            if not clickData or "points" not in clickData:
                return ""

            dataset = explorer.get_regulome_data(scheme_id, measurement_id)
            terms_dict = dataset.regulomes_datasets[category]

            point = clickData["points"][0]
            term_code = point["customdata"]

            if term_code in terms_dict:
                term: RegulomeTerm = terms_dict[term_code]

                rows = []
                for row_id, prot, gene, cyt_fc, ne_fc in zip(term.sig_row_ids, term.sig_proteins, term.sig_genes, term.cyt_sig_fc_values, term.ne_sig_fc_values):
                    rows.append({
                        "id": row_id,
                        "UniProt ID": prot,
                        "Gene ID": gene,
                        "CYT FC (log2)": round(cyt_fc, 3),
                        "NE FC (log2)": round(ne_fc, 3),
                    })

                term_list_content = [
                    html.H4(f"Term: {term.name} ({term_code})"),
                        html.Div([html.Button("Download TSV", id=download_btn_id),
                            dcc.Download(id=download_id),
                            dcc.Store(id=term_store_id, data={"category": cat_displ_name,"name": term.name, "code": term_code})],
                            style={"margin": "6px 0"}),
                    dash_table.DataTable(
                        id=term_table_id,
                        columns=[
                            {"name": "Row ID", "id": "id"},
                            {"name": "UniProt ID", "id": "UniProt ID"},
                            {"name": "Gene ID", "id": "Gene ID"},
                            {"name": "CYT FC (log2)", "id": "CYT FC (log2)"},
                            {"name": "NE FC (log2)", "id": "NE FC (log2)"},
                        ],
                        data=rows,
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
                            {"if": {"column_id": "UniProt ID"}, "width": "5%"},
                            {"if": {"column_id": "UniProt ID"}, "width": "25%"},
                            {"if": {"column_id": "Gene ID"}, "width": "25%"},
                        ],
                        style_data_conditional=[
                            {"if": {"row_index": "odd"}, "backgroundColor": "#fafafa"},
                        ],
                        page_action="none",
                        sort_action="native",
                        filter_action="native",
                    )
                ]

                return term_list_content

            return ""


        @app.callback(
            Output(download_id, "data"),
            Input(download_btn_id, "n_clicks"), # number of clicks on button
            State(term_table_id, "derived_virtual_data"),
            State(term_store_id, "data"),
            prevent_initial_call=True
        )
        def download_proteins_table(n_clicks, table_rows, term_store_data):
            """Triggers a TSV download of the currently displayed protein table.

            Converts the visible (filtered/sorted) DataTable rows to a TSV file
            and sends it to the browser. Does nothing if the button has not been
            clicked or the table contains no rows.

            Args:
                n_clicks: Number of times the download button has been clicked.
                table_rows: List of row dicts currently visible in the DataTable
                    after any filtering or sorting applied by the user.
                term_store_data: Dict stored in the dcc.Store containing
                    'category', 'name', and 'code' of the selected term.

            Returns:
                A dcc.send_data_frame payload for the TSV download, or
                no_update if no data is available.
            """
            if not n_clicks or not table_rows:
                return no_update # no data -> no download

            term_category = term_store_data["category"]
            term_code = term_store_data["code"]
            df = pd.DataFrame(table_rows)
            download_data = dcc.send_data_frame(df.to_csv, f"{term_category}_{term_code}_protein_list.tsv", sep='\t', index=False)
            return download_data


        @app.callback(
            Output(download_terms_id, "data"),
            Input(download_terms_btn_id, "n_clicks"),
            State(ui_ids.measurement_id_store, 'data'),
            State(ui_ids.scheme_id_store, 'data'),
            prevent_initial_call=True
        )
        def export_all_terms(n_clicks, measurement_id, scheme_id, category=category):
            """Exports all regulome terms and their significant proteins as a TSV file.

            Writes a tab-separated file where each term is represented by a
            summary row followed by individual protein rows. Does nothing if
            the button has not been clicked or no dataset is loaded.

            Args:
                n_clicks: Number of times the export button has been clicked.
                measurement_id: Identifier of the currently selected measurement.
                scheme_id: Identifier of the currently selected scheme.
                category: The regulome category key whose terms should be exported.

            Returns:
                A dcc.send_string payload for the TSV download, or no_update
                if no data is available.
            """
            if not n_clicks:
                return no_update
            dataset = explorer.get_regulome_data(scheme_id, measurement_id)
            if dataset is None or category not in dataset.regulomes_datasets:
                return no_update
            terms = dataset.regulomes_datasets[category]
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t")
            writer.writerow(['type', 'cyt_sum', 'ne_sum', 'cyt_avg', 'ne_avg', 'num. proteins', 'code', 'name'])
            for term in terms.values():
                num_sig_proteins = len(term.sig_proteins)
                writer.writerow(['Term', term.cyt_sum_fc, term.ne_sum_fc, term.cyt_avg_fc, term.ne_avg_fc, num_sig_proteins, term.code, term.name])
                for prot, gene, cyt_fc, ne_fc in zip(term.sig_proteins, term.sig_genes, term.cyt_sig_fc_values, term.ne_sig_fc_values):
                    writer.writerow(['Prot', prot, gene, cyt_fc, ne_fc])
            filename = f"{dataset.name}_{category}_regulome_terms.tsv"
            return dcc.send_string(buf.getvalue(), filename)


        @app.callback(
            Output(prot_graph_id, "figure"),
            Input(reg_graph_id, "clickData"),
            State(ui_ids.measurement_id_store, 'data'),
            State(ui_ids.scheme_id_store, 'data'),
            prevent_initial_call=True
        )
        def update_proteines_figure(clickData, measurement_id, scheme_id, category=category):
            """Updates the proteins scatter figure when a regulome term is clicked.

            Looks up the term corresponding to the clicked point and passes it
            to the explorer to render the proteins figure. If no valid point is
            clicked, the figure is rendered without a selected term.

            Args:
                clickData: Plotly click-event payload from the regulome graph.
                measurement_id: Identifier of the currently selected measurement.
                scheme_id: Identifier of the currently selected scheme.
                category: The regulome category key for the clicked term.

            Returns:
                A Plotly figure object showing the proteins for the selected
                term, or the default proteins figure if no term is selected.
            """
            dataset = explorer.get_regulome_data(scheme_id, measurement_id)
            terms_dict = dataset.regulomes_datasets[category]
            term = None
            if clickData and "points" in clickData:
                point = clickData["points"][0]
                term_code = point["customdata"]
                if term_code in terms_dict:
                    term: RegulomeTerm = terms_dict[term_code]
            fig = explorer.create_proteines_fig(dataset, term)
            return fig
