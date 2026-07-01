"""Entry point for the RegulomeExplorer Plotly Dash web application.

Initializes the Dash app, sets up the RegulomeExplorer backend, builds the
layout from regulome and treatment-scheme data, and registers all UI callbacks.
Optionally profiles startup using pyinstrument when PROFILING is enabled.
"""
import sys
import os
from pyinstrument import Profiler
from dash import Dash

path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if path not in sys.path:
    sys.path.append(path)

from apps.RegulomeExplorer import RegulomeExplorer

from apps.ui.layouts.main_layout import create_main_layout
from apps.ui.layouts.regulome_layout import create_regulomes_layout
import apps.ui.callbacks.main_callbacks as main_callbacks
import apps.ui.callbacks.regulome_callbacks as regulome_callbacks

CACHE_FOLDER_NAME = 'cache-directory'
REGULOME_DATA_CACHE_FOLDER_NAME = 'regulome-data-cache'
DAVID_CACHE_FOLDER_NAME = 'david-cache'

VERSION = '1.1.0'

PROFILING = False
    
# start profiling in debug mode:
if PROFILING:
    profiler = Profiler()
    profiler.start()




# --- startup code for plotly dash app: ---



# Dash app
print("Creating dash app..")
app = Dash( __name__,
            requests_pathname_prefix='/RegulomeExplorer/',  # this must match the Nginx location
            routes_pathname_prefix="/RegulomeExplorer/",
            suppress_callback_exceptions=True # needed, as the button and download object will be created later by another callback when clicking on a term
        )

# app.enable_dev_tools(debug=True) # enable this to show debug tools also in production
server = app.server  # Needed for Gunicorn
REGULOME_DATA_CACHE_DIR = os.path.join(CACHE_FOLDER_NAME, REGULOME_DATA_CACHE_FOLDER_NAME)
DAVID_CACHE_DIR = os.path.join(CACHE_FOLDER_NAME, DAVID_CACHE_FOLDER_NAME)
explorer: RegulomeExplorer = RegulomeExplorer(
    server,
    cache_dir=REGULOME_DATA_CACHE_DIR,
    david_cache_dir=DAVID_CACHE_DIR
)

#filepath = "./data/220802_SMM_Breastcancer_P17_T002.txt"
#filepath = "./data/210910_SW480_Au-CN_protein groups.txt"
#data = explorer.load_dataset_from_file(filepath)
#explorer.load_dataset_from_db()



regulome_names, regulome_layouts = create_regulomes_layout()
treatment_scheme_ui_list = explorer.get_treatment_schemes()
app.layout = create_main_layout(treatment_scheme_ui_list, regulome_names, regulome_layouts, VERSION)

main_callbacks.register_callbacks(app, explorer)

regulome_callbacks.register_regulome_callbacks(app, explorer)
    
    
print("App created.")
if PROFILING:
    profiler.stop()
    print(profiler.output_text(unicode=True, color=True, show_all=False))


if __name__ == "__main__":
    print("Starting local app server.")
    app.run(debug=__debug__, host="127.0.0.1", port=8055) # read out the python debug flag with __debug__
    
