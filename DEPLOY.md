# Deploying Sentinel

The **web app is already static** (GitHub Pages serves it with no backend). You
only need to deploy the backend to unlock *scoring arbitrary sequences* on the
live site — "Score your own Fv", plus live mutation suggestions and redesign for
any antibody (not just the precomputed library).

## 1. Deploy the backend (pick one)

### Render (easiest, free tier)
1. Push this repo to GitHub (already done).
2. On https://render.com → **New + → Blueprint** → connect the repo. It reads
   `render.yaml` and builds the `Dockerfile` automatically.
   (Or **New + → Web Service → Docker** and point it at the repo.)
3. Wait for the build; you'll get a URL like `https://sentinel-api.onrender.com`.
4. Check it: open `https://sentinel-api.onrender.com/api/health` → `{"ok": true}`.

### Docker anywhere (Railway / Fly / a VPS)
```bash
docker build -t sentinel .
docker run -p 8000:8000 sentinel
# open http://localhost:8000/api/health
```

> Free tiers sleep when idle — the first request after a nap takes ~30 s to wake.

## 2. Point the live site at the backend

No rebuild needed. On the live site, either:

- **URL param:** open `https://mini-duncan.github.io/Sentinel/?api=https://sentinel-api.onrender.com`
  (the app remembers it in `localStorage`), **or**
- Click **Connect backend** in the header, paste the API URL, and hit Connect.

Once connected, the header shows "live backend", and the "Score your own Fv",
mutation designer, and redesign panels work for any sequence you paste.

## 3. (Optional) Serve the whole app from the backend

The FastAPI app also serves the built SPA at `/`, so `https://<your-api>/` is a
full working deployment on its own if you'd rather not use GitHub Pages.
