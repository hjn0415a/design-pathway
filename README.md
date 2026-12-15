# Design Pathway

This repository contains the Streamlit frontend and FastAPI backend.

## Start locally

1. Copy `.env.example` to `.env` at the repository root and set `INTERNAL_API_KEY`.
2. From this directory, run `docker compose up --build`.
3. Open the frontend at `http://localhost:8501`; the backend is exposed at `http://localhost:8001`.

The frontend and backend share `backend/users` for workspaces. The backend SQLite database is persisted in `backend/data/app.db`.

Use `docker compose --profile prod up --build` to also start nginx.

## Local port override

The committed Compose file exposes the frontend on port 8501. If that port is
already in use locally, create `docker-compose.local.yml` (this file is ignored
by Git) and start with `docker compose -f docker-compose.yml -f docker-compose.local.yml up -d --no-build`.
