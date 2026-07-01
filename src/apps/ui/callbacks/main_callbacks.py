"""Registers the main Dash callbacks for the regulome explorer UI.

This module wires together the interactive components of the dashboard,
handling dataset selection, table population, volcano plot rendering and
searching, and TSV download triggers.
"""

from dash import dcc, html, Output, Input, State, no_update, ALL, callback_context
import pandas as pd
from apps.ui import ui_ids

from apps.RegulomeExplorer import RegulomeExplorer

def register_callbacks(app, explorer: RegulomeExplorer):
    """Registers all main Dash callbacks with the given app instance.

    Args:
        app: The Dash application instance to attach callbacks to.
        explorer: The RegulomeExplorer instance used to retrieve and process
            regulome datasets.
    """

    def _build_volcano_download_df(dataset, fraction):
        """Builds a DataFrame of volcano plot data points suitable for download.

        Only includes rows where both the fold-change and p-value are non-NaN,
        matching exactly the points shown in the volcano plot.

        Args:
            dataset: The regulome dataset containing protein and gene identifiers.
            fraction: The fraction object (e.g. cyt or ne) holding fc_values
                and p_values.

        Returns:
            A DataFrame with columns ProteinId, GeneId, log2_FoldChange, and
            PValue, containing one row per valid volcano plot point.
        """
        rows = []
        for prot_id, gene_id, fc_value, p_value in zip(
            dataset.proteome_proteins,
            dataset.proteome_genes,
            fraction.fc_values,
            fraction.p_values,
        ):
            # Export exactly the points shown in the volcano plot (rows with valid x and y values).
            if pd.isna(fc_value) or pd.isna(p_value):
                continue
            rows.append(
                {
                    "ProteinId": prot_id,
                    "GeneId": gene_id,
                    "log2_FoldChange": fc_value,
                    "PValue": p_value,
                }
            )
        return pd.DataFrame(rows, columns=["ProteinId", "GeneId", "log2_FoldChange", "PValue"])

    def _build_volcano_search_options(dataset, fraction):
        """Builds a deduplicated list of search option labels for a volcano plot.

        Each label combines the protein ID and gene ID in the format
        "ProteinId (GeneId)". Only entries with valid fold-change and p-value
        are included.

        Args:
            dataset: The regulome dataset containing protein and gene identifiers.
            fraction: The fraction object (e.g. cyt or ne) holding fc_values
                and p_values.

        Returns:
            A list of unique label strings for use as datalist options.
        """
        options = []
        seen = set()
        for prot_id, gene_id, fc_value, p_value in zip(
            dataset.proteome_proteins,
            dataset.proteome_genes,
            fraction.fc_values,
            fraction.p_values,
        ):
            if pd.isna(fc_value) or pd.isna(p_value):
                continue
            label = f"{prot_id} ({gene_id})"
            if label not in seen:
                seen.add(label)
                options.append(label)
        return options

    @app.callback(
    Output({'type': 'regulome-view', 'index': ALL}, 'style'),
    Input(ui_ids.regulome_selector_dropdown, 'value'),
    State({'type': 'regulome-view', 'index': ALL}, 'id'),
    prevent_initial_call=False)
    def select_regulome_view(selected_idx, view_ids):
        """Shows the selected regulome view panel and hides all others.

        Args:
            selected_idx: Index of the view to display; defaults to 0 if None.
            view_ids: List of id dicts for all regulome-view components.

        Returns:
            A list of style dicts setting display to 'block' for the selected
            view and 'none' for all others.
        """
        if not view_ids:
            return []
        visible_index = 0 if selected_idx is None else selected_idx
        return [
            {'display': 'block'} if view_id['index'] == visible_index else {'display': 'none'}
            for view_id in view_ids
        ]

    @app.callback(
    Output(ui_ids.scheme_id_store, 'data'),
    Output(ui_ids.measurement_id_store, 'data'),
    Output(ui_ids.measurement_dropdown, 'options'),
    Input(ui_ids.treatment_scheme_dropdown, 'value'),
    prevent_initial_call=True)
    def scheme_selected(scheme_id, explorer = explorer):
        """Updates stores and measurement dropdown when a treatment scheme is chosen.

        Args:
            scheme_id: The identifier of the selected treatment scheme.
            explorer: The RegulomeExplorer instance used to look up measurements.

        Returns:
            A tuple of (scheme_id, measurement_id, measurements_ui_list) where
            measurement_id is reset to -1 and measurements_ui_list contains the
            available measurement options for the selected scheme.
        """
        if scheme_id is None:
            return -1, -1, []

        measurements_ui_list = explorer.get_measurements_for_scheme(scheme_id)
        measurement_id = -1 # reset to not selected
        return scheme_id, measurement_id, measurements_ui_list


    @app.callback(
    Output(ui_ids.measurement_id_store, 'data', allow_duplicate=True),
    Output(ui_ids.dataset_label, 'children'),
    Input(ui_ids.measurement_dropdown, 'value'),
    State(ui_ids.treatment_scheme_dropdown, 'value'),
    prevent_initial_call=True)
    def measurement_selected(measurement_id, scheme_id):
        """Updates the measurement store and dataset label when a measurement is chosen.

        Args:
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A tuple of (measurement_id, dataset_label_text) where dataset_label_text
            shows either a prompt to select a dataset or the name of the loaded dataset.
        """
        if scheme_id is None or measurement_id is None:
            measurement_id = -1
            return measurement_id, "Dataset: Please select one..."

        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        dataset_label_text = f"Dataset: {dataset.name}"

        return  measurement_id, dataset_label_text

    @app.callback(
    Output(ui_ids.dataset_label, 'children', allow_duplicate=True),
    Input(ui_ids.measurement_dropdown, 'value'),
    prevent_initial_call=True)
    def measurement_selected_update_label(measurement_id):
        """Sets the dataset label to a loading indicator when a measurement is selected.

        Args:
            measurement_id: The identifier of the newly selected measurement.

        Returns:
            A string label indicating that the dataset is loading, or a prompt
            to select one if no measurement is chosen.
        """
        if measurement_id is None:
            return "Dataset: Please select one..."

        return "Dataset: Loading..."

    @app.callback(
    Output(ui_ids.proteome_table, 'data'),
    Output(ui_ids.extremes_table, 'data'),
    Input(ui_ids.measurement_id_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def update_tables(measurement_id, scheme_id):
        """Populates the proteome and extremes tables for the selected dataset.

        Args:
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A tuple of (proteome_table_data, extremes_table_data) as lists of
            row dicts, or (None, None) if no dataset is available.
        """
        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return None, None

        # generate data for the full proteome table:
        proteome_table_data = explorer.create_proteome_table_data(dataset)
        extremes_table_data = explorer.create_extremes_table_data(dataset)

        return  proteome_table_data, extremes_table_data


    @app.callback(
    Output(ui_ids.volcano_search_cyt_suggestions, 'children'),
    Output(ui_ids.volcano_search_ne_suggestions, 'children'),
    Output(ui_ids.volcano_search_cyt, 'value'),
    Output(ui_ids.volcano_search_ne, 'value'),
    Input(ui_ids.measurement_id_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def update_volcano_search_options(measurement_id, scheme_id):
        """Rebuilds the autocomplete option lists for the volcano plot search fields.

        Also resets the search input values to empty strings when the dataset changes.

        Args:
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A tuple of (cyt_options, ne_options, cyt_value, ne_value) where
            cyt_options and ne_options are lists of html.Option elements, and
            cyt_value and ne_value are empty strings to reset the inputs.
        """
        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return [], [], None, None

        cyt_options = [html.Option(value=label) for label in _build_volcano_search_options(dataset, dataset.cyt)]
        ne_options = [html.Option(value=label) for label in _build_volcano_search_options(dataset, dataset.ne)]
        return cyt_options, ne_options, '', ''


    @app.callback(
    Output(ui_ids.volcano_search_cyt_query_store, 'data'),
    Output(ui_ids.volcano_search_ne_query_store, 'data'),
    Input(ui_ids.measurement_id_store, 'data'),
    Input(ui_ids.volcano_search_cyt, 'value'),
    Input(ui_ids.volcano_search_ne, 'value'),
    State(ui_ids.volcano_search_cyt_query_store, 'data'),
    State(ui_ids.volcano_search_ne_query_store, 'data'),
    prevent_initial_call=True)
    def persist_volcano_queries(
        measurement_id,
        input_cyt,
        input_ne,
        stored_query_cyt,
        stored_query_ne,
    ):
        """Persists the active volcano search queries across callback triggers.

        Resets both queries when a new measurement is loaded. Otherwise updates
        only the query corresponding to the field that triggered the callback.

        Args:
            measurement_id: The identifier of the selected measurement; used to
                detect dataset changes.
            input_cyt: Current text value of the cytoplasm search input.
            input_ne: Current text value of the nuclear extraction search input.
            stored_query_cyt: Previously persisted cytoplasm search query.
            stored_query_ne: Previously persisted nuclear extraction search query.

        Returns:
            A tuple of (query_cyt, query_ne) with the updated query strings.
        """
        triggered = callback_context.triggered_id
        if triggered == ui_ids.measurement_id_store:
            return '', ''

        query_cyt = '' if stored_query_cyt is None else stored_query_cyt
        query_ne = '' if stored_query_ne is None else stored_query_ne

        if triggered == ui_ids.volcano_search_cyt and input_cyt is not None:
            query_cyt = input_cyt.strip()

        if triggered == ui_ids.volcano_search_ne and input_ne is not None:
            query_ne = input_ne.strip()

        return query_cyt, query_ne


    @app.callback(
    Output(ui_ids.volcano_graph, 'figure'),
    Input(ui_ids.measurement_id_store, 'data'),
    Input(ui_ids.volcano_search_cyt_query_store, 'data'),
    Input(ui_ids.volcano_search_ne_query_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def update_volcano_figure(measurement_id, query_cyt_store, query_ne_store, scheme_id):
        """Renders the combined volcano figure for the selected dataset and search queries.

        Args:
            measurement_id: The identifier of the selected measurement.
            query_cyt_store: Active search query for the cytoplasm volcano.
            query_ne_store: Active search query for the nuclear extraction volcano.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A Plotly figure object with both volcano plots, or None if no dataset
            is available.
        """
        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return None

        return explorer.create_volcanos_fig(dataset, query_cyt=query_cyt_store, query_ne=query_ne_store)


    @app.callback(
    Output(ui_ids.volcano_search_cyt, 'value', allow_duplicate=True),
    Input(ui_ids.volcano_search_cyt_clear_btn, 'n_clicks'),
    prevent_initial_call=True)
    def clear_volcano_search_cyt(n_clicks):
        """Clears the cytoplasm volcano search input when the clear button is clicked.

        Args:
            n_clicks: Number of times the clear button has been clicked.

        Returns:
            An empty string to reset the search field, or no_update if the
            button has not been clicked.
        """
        if not n_clicks:
            return no_update
        return ''


    @app.callback(
    Output(ui_ids.volcano_search_ne, 'value', allow_duplicate=True),
    Input(ui_ids.volcano_search_ne_clear_btn, 'n_clicks'),
    prevent_initial_call=True)
    def clear_volcano_search_ne(n_clicks):
        """Clears the nuclear extraction volcano search input when the clear button is clicked.

        Args:
            n_clicks: Number of times the clear button has been clicked.

        Returns:
            An empty string to reset the search field, or no_update if the
            button has not been clicked.
        """
        if not n_clicks:
            return no_update
        return ''


    # Download extremes table data when pressing download button:
    @app.callback(
    Output(ui_ids.extremes_download, "data"),
    Input(ui_ids.extremes_download_btn, "n_clicks"), # number of clicks on button
    State(ui_ids.extremes_table, "derived_virtual_data"),
    prevent_initial_call=True)
    def download_extremes(n_clicks, table_rows):
        """Triggers a TSV download of the extremes table when the download button is clicked.

        Args:
            n_clicks: Number of times the download button has been clicked.
            table_rows: Current rows of the extremes table as a list of dicts,
                reflecting any active filters or sort order.

        Returns:
            A dcc.send_data_frame payload for the TSV download, or no_update if
            there are no clicks or no data.
        """
        if not n_clicks or not table_rows:
            return no_update # no data -> no download

        df = pd.DataFrame(table_rows)
        download_data = dcc.send_data_frame(df.to_csv, f"extremes_list.tsv", sep='\t', index=False)
        return download_data


    # Download proteome table data when pressing download button:
    @app.callback(
    Output(ui_ids.proteome_download, "data"),
    Input(ui_ids.proteome_download_btn, "n_clicks"), # number of clicks on button
    State(ui_ids.proteome_table, "derived_virtual_data"),
    prevent_initial_call=True)
    def download_proteome(n_clicks, table_data):
        """Triggers a TSV download of the proteome table when the download button is clicked.

        Args:
            n_clicks: Number of times the download button has been clicked.
            table_data: Current rows of the proteome table as a list of dicts,
                reflecting any active filters or sort order.

        Returns:
            A dcc.send_data_frame payload for the TSV download, or no_update if
            there are no clicks or no data.
        """
        if not n_clicks or not table_data:
            return no_update # no data -> no download

        df = pd.DataFrame(table_data)
        download_data = dcc.send_data_frame(df.to_csv, f"proteome.tsv", sep='\t', index=False)
        return download_data


    @app.callback(
    Output(ui_ids.volcano_download_cyt, "data"),
    Input(ui_ids.volcano_download_cyt_btn, "n_clicks"),
    State(ui_ids.measurement_id_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def download_volcano_cyt(n_clicks, measurement_id, scheme_id):
        """Triggers a TSV download of the cytoplasm volcano data when the button is clicked.

        Args:
            n_clicks: Number of times the download button has been clicked.
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A dcc.send_data_frame payload for the TSV download, or no_update if
            the button has not been clicked or no dataset is available.
        """
        if not n_clicks:
            return no_update

        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return no_update

        df = _build_volcano_download_df(dataset, dataset.cyt)
        filename = f"{dataset.name}_volcano_CYT.tsv"
        return dcc.send_data_frame(df.to_csv, filename, sep='\t', index=False)


    @app.callback(
    Output(ui_ids.volcano_download_ne, "data"),
    Input(ui_ids.volcano_download_ne_btn, "n_clicks"),
    State(ui_ids.measurement_id_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def download_volcano_ne(n_clicks, measurement_id, scheme_id):
        """Triggers a TSV download of the nuclear extraction volcano data when the button is clicked.

        Args:
            n_clicks: Number of times the download button has been clicked.
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A dcc.send_data_frame payload for the TSV download, or no_update if
            the button has not been clicked or no dataset is available.
        """
        if not n_clicks:
            return no_update

        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return no_update

        df = _build_volcano_download_df(dataset, dataset.ne)
        filename = f"{dataset.name}_volcano_NE.tsv"
        return dcc.send_data_frame(df.to_csv, filename, sep='\t', index=False)


    @app.callback(
    Output(ui_ids.proteome_values_graph, "figure"),
    Input(ui_ids.proteome_table, "active_cell"),
    Input(ui_ids.proteome_table, 'data'),
    State(ui_ids.measurement_id_store, 'data'),
    State(ui_ids.scheme_id_store, "data"),
    prevent_initial_call=True)
    def row_selected(active_cell, table_data, measurement_id, scheme_id):
        """Renders the LFQ comparison figure for the protein selected in the proteome table.

        Args:
            active_cell: Dict describing the currently active table cell, including
                row_id and column information.
            table_data: Full list of row dicts currently displayed in the proteome table.
            measurement_id: The identifier of the selected measurement.
            scheme_id: The identifier of the currently selected treatment scheme.

        Returns:
            A Plotly figure showing the LFQ values for the selected protein, or
            None if no dataset is available.
        """
        prot_id = ""
        if table_data and active_cell:
            row_id = active_cell["row_id"]
            prot_id = table_data[row_id]['UniProtId']

        dataset = explorer.get_regulome_data(scheme_id, measurement_id)
        if dataset is None:
            return None

        figure = explorer.create_lfq_compare_figure(dataset, prot_id)
        return figure





