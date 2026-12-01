"""Persistent scientific memory. PostgreSQL unavailable on this host -> SQLite
(stdlib) with identical provenance semantics (documented deviation from prompt
section 10). Every row carries provenance + uncertainty + software/version tags.
"""
from __future__ import annotations

import json
import sqlite3
import time

SCHEMA = """
CREATE TABLE IF NOT EXISTS candidates (
  id TEXT PRIMARY KEY, formula TEXT, template TEXT, cif TEXT,
  generation_ts REAL, tags TEXT
);
CREATE TABLE IF NOT EXISTS calculations (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  candidate_id TEXT, stage TEXT, backend TEXT, ts REAL,
  input_json TEXT, output_json TEXT, cost_seconds REAL, status TEXT,
  provenance TEXT
);
CREATE TABLE IF NOT EXISTS properties (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  candidate_id TEXT, property TEXT, value REAL, uncertainty REAL,
  unit TEXT, provenance TEXT, measured_vs_extrapolated TEXT, ts REAL
);
"""


class Memory:
    def __init__(self, path: str = "amde.db"):
        self.conn = sqlite3.connect(path)
        self.conn.executescript(SCHEMA)
        self.conn.commit()

    def add_candidate(self, cand: dict):
        self.conn.execute(
            "INSERT OR REPLACE INTO candidates VALUES (?,?,?,?,?,?)",
            (cand["id"], cand["formula"], cand.get("template", ""),
             cand["structure"].to(fmt="cif"), time.time(), json.dumps(cand.get("tags", {}))),
        )
        self.conn.commit()

    def add_calc(self, candidate_id: str, stage: str, backend: str, inp: dict,
                 out: dict, cost_s: float, status: str, provenance: str):
        cur = self.conn.execute(
            "INSERT INTO calculations (candidate_id,stage,backend,ts,input_json,output_json,cost_seconds,status,provenance)"
            " VALUES (?,?,?,?,?,?,?,?,?)",
            (candidate_id, stage, backend, time.time(), json.dumps(inp, default=str),
             json.dumps(out, default=str), cost_s, status, provenance),
        )
        self.conn.commit()
        return cur.lastrowid

    def add_property(self, candidate_id: str, prop: str, value, uncertainty, unit, provenance, mv: str):
        self.conn.execute(
            "INSERT INTO properties (candidate_id,property,value,uncertainty,unit,provenance,measured_vs_extrapolated,ts)"
            " VALUES (?,?,?,?,?,?,?,?)",
            (candidate_id, prop, value, uncertainty, unit, provenance, mv, time.time()),
        )
        self.conn.commit()

    def properties(self, candidate_id: str) -> list[tuple]:
        return self.conn.execute(
            "SELECT property,value,uncertainty,unit,provenance,measured_vs_extrapolated FROM properties WHERE candidate_id=?",
            (candidate_id,),
        ).fetchall()

    def all_candidates(self) -> list[tuple]:
        return self.conn.execute("SELECT id,formula,template FROM candidates").fetchall()

    def close(self):
        self.conn.close()
