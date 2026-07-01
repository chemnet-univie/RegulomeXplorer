### dash app systemd service:

## Prerequisites
Gunicorn has to be installed on the conda env on the server:
conda install gunicorn

try first starting gunicorn directly:
- go to project root folder
- in terminal: gunicorn src.apps.regulome_dash_app:server --bind 127.0.0.1:8050 --workers 2 --log-level info

## Server: 
chemnettools.anc.univie.ac.at
Filepath of systemd script: /etc/systemd/system/regulome_explorer_dash.service

## Script:

[Unit]
Description=Gunicorn service for Dash app (Regulome Explorer)
After=network.target

[Service]
User=muiberacker
WorkingDirectory=/mnt/data/muiberacker/metalo
Environment="PATH=/mnt/data/muiberacker/miniconda3/envs/py311_metalo/bin/python"
Environment="R_HOME=/mnt/data/muiberacker/miniconda3/envs/py311_metalo/lib/R"
ExecStart=/mnt/data/muiberacker/miniconda3/envs/py311_metalo/bin/gunicorn src.apps.regulome_dash_app:server --bind 127.0.0.1:8055 --workers 1 --log-level info

Restart=always
RestartSec=10

[Install]
WantedBy=multi-user.target

## Update after changes to script:

# After editing the file:
sudo systemctl daemon-reload
sudo systemctl restart regulome_explorer_dash.service

# Then check:
sudo systemctl status regulome_explorer_dash.service


## Migrate changes to the conda env to the chemnettools server
# On dev machine terminal:
conda env export --from-history > env_metalo.yml
# On server terminal:
conda env remove -n py311_metalo
conda env create -f env_metalo.yml
conda activate py311_metalo

## Nginx server
# location of nginx config on chemnettools
/etc/nginx/sites-enabled/default 

# After changes: restart nginx:
First test if config is ok:
sudo nginx -t
Then restart:
sudo systemctl reload nginx

## Debugging on Server
# How to kill the debug process 
e.g. if VS code crashed or lost connection

First find the process via the port (e.g. 8055) in the command line:
lsof -i :8055
This prints the PID number of the process. There could be more than one process listed.
Now kill the first one (or the one which has a unique PID):
kill "PID"

## Conda environment
# Rebuilding the env
Install the following modules:
modules = ['numpy','pandas','plotly','dash','flask-caching','pyinstrument','matplotlib','scipy','statsmodels','rpy2','sqlalchemy','pymysql','suds']
Install limma from the bioconda channel:
conda install -c bioconda bioconductor-limma
conda install gunicorn

