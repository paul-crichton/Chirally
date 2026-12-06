# Running the engine on a Linux server (the i5)

This puts the engine on an always-on machine on the LAN, behind Caddy with TLS, and serves the built
Chirally app from the same address. Nothing here has been run on the i5 yet: check each step there.

## 1. Engine

```sh
sudo useradd --system --home /opt/chirally --shell /usr/sbin/nologin chirally
sudo mkdir -p /opt/chirally/engine
sudo cp engine/chirally_engine.py /opt/chirally/engine/
sudo micromamba create -y -p /opt/chirally/env -f engine/deploy/environment.yml
sudo cp engine/deploy/chirally-engine.env.example /etc/chirally-engine.env   # then edit: token, origins, cores
sudo chmod 600 /etc/chirally-engine.env
sudo cp engine/deploy/chirally-engine.service /etc/systemd/system/
sudo systemctl daemon-reload && sudo systemctl enable --now chirally-engine
curl -s http://127.0.0.1:8766/health        # {"ok": true, ...}
journalctl -u chirally-engine -f            # logs
```

Check the engine's own tests in the conda environment:
`/opt/chirally/env/bin/python engine/test_engine.py` (18 checks).

## 2. App and proxy

```sh
npm ci && npm run build                     # on any machine; copy dist/ to the server
sudo mkdir -p /srv/chirally && sudo cp -r dist /srv/chirally/
sudo cp engine/deploy/Caddyfile /etc/caddy/Caddyfile   # edit the host name first
sudo systemctl reload caddy
curl -sk https://chirally.lan/engine/health
```

Open `https://chirally.lan`, go to the React tab, press **Address…**, leave the address blank or set
`wss://chirally.lan/engine`, and enter the token. A Chirally page on the Mac (`npm run dev`) can use the
server the same way; if the server stops answering, the tab falls back to the engine on the Mac.

## 3. Security checklist

- The engine listens on 127.0.0.1 only; Caddy is the only way in.
- Caddy refuses non-LAN addresses; also block 443 from outside in the firewall. For remote use, go
  through Tailscale or WireGuard, never an open port.
- Always set `CHIRALLY_ENGINE_TOKEN` on the server. The engine checks `Origin` as well, but scripts can
  omit it.
- The systemd unit runs unprivileged, read-only, with outbound network blocked and memory capped.
- If the i5 is the Proxmox host with ZFS, cap the ARC (e.g. 2 GB) so the engine has memory.

## 4. Acceptance on the i5 (Phase 3)

- 4 concurrent 16-atom sessions, timed from a client including the round trip, each within 25% of a
  lone session (cores pinned with `CHIRALLY_ENGINE_CPUS`).
- Stopping the service mid-run: the page keeps the scene and offers Resume, or falls back to the Mac.
