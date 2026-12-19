"""Append-only cache for one public panel. One writer, atomic batches, no pickles."""
from contextlib import contextmanager, closing
import hashlib
from io import BytesIO
import json
import sqlite3

import numpy as np


def encode(value):
    return json.dumps(value, separators=(",", ":"), allow_nan=False).encode()


def sha(*parts):
    h = hashlib.sha256()
    for part in parts:
        h.update(len(part).to_bytes(8, "little"))
        h.update(part)
    return h.hexdigest()


def pack(**arrays):
    f = BytesIO()
    np.savez(f, **arrays)
    return f.getvalue()


def unpack(blob):
    with np.load(BytesIO(blob), allow_pickle=False) as arrays:
        return dict(arrays)


def key_for(task, people):
    a, b, fraction = task
    return [a, b, fraction, people[a], people[b]]


class Store:
    def __init__(self, db, token):
        self.db = db
        self.token = token
        db.execute("CREATE TABLE IF NOT EXISTS items (kind TEXT, id BLOB, value BLOB NOT NULL,"
                   " digest TEXT NOT NULL, PRIMARY KEY(kind, id))")
        if not db.execute("SELECT 1 FROM items LIMIT 1").fetchone():
            self.add("version", "", token.encode())
        if self.get("version", "") != token.encode():
            raise ValueError("Cache identity changed. Choose a new database.")

    def add(self, kind, key, value):
        idx = encode(key)
        tag = sha(self.token.encode(), kind.encode(), idx, value)
        self.db.execute("INSERT INTO items VALUES (?,?,?,?)", (kind, idx, value, tag))
        return tag

    def get(self, kind, key, optional=False):
        idx = encode(key)
        row = self.db.execute("SELECT value, digest FROM items WHERE kind=? AND id=?",
                              (kind, idx)).fetchone()
        if row is None:
            if optional:
                return None
            raise ValueError(f"Missing {kind} record {key}")
        data, tag = row
        if tag != sha(self.token.encode(), kind.encode(), idx, data):
            raise ValueError(f"Damaged or incompatible {kind} record {key}")
        return data

    def count(self, kind):
        return self.db.execute("SELECT count(*) FROM items WHERE kind=?", (kind,)).fetchone()[0]


@contextmanager
def transaction(path, token):
    with closing(sqlite3.connect(path, timeout=2)) as db, db:
        db.execute("BEGIN IMMEDIATE")
        yield Store(db, token)


def write_pair(store, key, result):
    row, values, flags = result
    fields = encode({k: str(v) for k, v in row.items()})
    if values.dtype != np.float64 or flags.dtype != np.float32 or values.shape != flags.shape:
        raise ValueError("Unexpected window format")
    store.add("pair", key, fields + b"\n" + values.tobytes() + flags.tobytes())


def read_pair(store, key, size):
    data = store.get("pair", key, optional=True)
    if data is None:
        return None
    fields, arrays = data.split(b"\n", 1)
    row = json.loads(fields)
    if [row["origin"], row["target"], int(row["retained"])] != key[:3] or len(arrays) != 12*size:
        raise ValueError("Wrong cached pair or window dimensions")
    return row, np.frombuffer(arrays, "d", size), np.frombuffer(arrays, "f", size, 8*size)
