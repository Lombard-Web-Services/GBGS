#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
serveur.py — Serveur local pour visualiser la suite BGS dans le navigateur.

Usage :
    python3 serveur.py          → http://localhost:8000/synthese.html
    python3 serveur.py 8080     → autre port

Ouvre automatiquement la page de synthèse (portail de navigation).
Aucune dépendance externe (bibliothèque standard uniquement).
"""
import http.server
import os
import socketserver
import sys
import webbrowser

PORT = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
ROOT = os.path.dirname(os.path.abspath(__file__))


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=ROOT, **kwargs)

    def end_headers(self):
        # toujours servir la dernière version (pas de cache pendant le développement)
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def log_message(self, fmt, *args):
        sys.stderr.write("  %s\n" % (fmt % args))


socketserver.TCPServer.allow_reuse_address = True

with socketserver.TCPServer(("", PORT), Handler) as httpd:
    url = f"http://localhost:{PORT}/synthese.html"
    print("=" * 62)
    print("  Suite BGS — serveur local")
    print(f"  → {url}")
    print("  (Ctrl+C pour arrêter)")
    print("=" * 62)
    try:
        webbrowser.open(url)
    except Exception:
        pass
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nServeur arrêté.")
