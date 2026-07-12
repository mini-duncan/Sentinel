# Sentinel backend — FastAPI scoring API.
# Build:  docker build -t sentinel .
# Run:    docker run -p 8000:8000 sentinel
FROM python:3.11-slim

WORKDIR /app

# Pipeline is pure-Python (antpack / biopython / freesasa / reportlab).
COPY requirements.txt ./requirements.txt
COPY server/requirements.txt ./server-requirements.txt
RUN pip install --no-cache-dir -r requirements.txt \
    && pip install --no-cache-dir fastapi "uvicorn[standard]"

COPY sentinel ./sentinel
COPY server ./server
COPY webapp ./webapp

ENV PORT=8000
EXPOSE 8000
CMD ["sh", "-c", "uvicorn server.app:app --host 0.0.0.0 --port ${PORT}"]
