# Xenium analysis

Web app and Python pipeline (Scanpy + Squidpy) for **10x Xenium** spatial transcriptomics.
The same code runs in two ways:

- **Guided web interface** for biologists: opened from a link in the browser, nothing to install.
- **Notebook and command line** for bioinformaticians: same functions, identical and reproducible results.

Steps: data → quality control → clustering → annotation → spatial maps → neighbourhood enrichment →
niches → spatially variable genes → composition → export.

## Run on a server (Docker)

Requirements: Linux with Docker and Docker Compose.

```bash
git clone <repository URL> xenium-app && cd xenium-app
sudo mkdir -p /srv/xenium/library /srv/xenium/sessions /srv/xenium/instrument
sudo chown -R 1000:1000 /srv/xenium/library /srv/xenium/sessions
# edit docker-compose.yml: folders, mem_limit, optional password
docker compose up -d --build
curl http://localhost:8501/_stcore/health    # -> ok
```

The app listens on port 8501. Update with `git pull && docker compose up -d --build`.

**Access.** The app has no user accounts. Put it behind a reverse proxy (HTTPS + login, ideally your
institution's single sign-on), reachable only from the internal network or VPN, and bind the container to
`127.0.0.1:8501`. The proxy must forward WebSockets. `XENIUM_APP_PASSWORD` adds a simple shared password.

## Configuration

| Variable | Default | Meaning |
|---|---|---|
| `XENIUM_LIBRARY_DIR` | `./data/library` | Shared archive (back it up) |
| `XENIUM_SESSION_DIR` | `./data/sessions` | Temporary session data, deleted automatically |
| `XENIUM_INSTRUMENT_DIR` | – | Optional read-only folder with existing Xenium outputs |
| `XENIUM_SESSION_GRACE_MIN` | 10 | Minutes after disconnection before session data is deleted |
| `XENIUM_SESSION_MAX_IDLE_H` | 12 | Hard limit for inactive sessions |
| `XENIUM_MAX_UPLOAD_MB` | 2048 | Upload limit shown to users (keep equal to `maxUploadSize` in `.streamlit/config.toml`) |
| `XENIUM_APP_PASSWORD` | – | Optional shared password |

**Uploaded data.** With "Save to the shared archive" ticked, the sample is stored permanently and visible to all
users; identical data is never stored twice. Unticked, it is visible only to the uploader and deleted when the
session ends.

## Use from code

```bash
pip install -r requirements.txt && pip install -e .
python -m xenium_pipeline template > params.json   # edit paths and parameters
python -m xenium_pipeline run params.json --out results
```

Or open `notebooks/xenium_analysis.ipynb`. The zip exported by the web app contains `params.json`, so any
analysis made in the interface can be rerun from code.

## Local test (no Docker)

```bash
pip install -r requirements.txt && pip install --no-deps -e .
streamlit run app.py          # http://localhost:8501, data in ./data
pytest                        # requires pytest
```

Synthetic example data: `python -c "from xenium_pipeline.synthetic import make_sample; make_sample('demo/sample1')"`.
