"""Unseal the audit partition only after committing the chosen path histories."""
from study import OUT, digest, locked, require
from checks import measure

DIRECT = "7ded1fb59c005600570eaf1d7e173a8c48b68938d934d1f05e4ad8097cff1c20"
REPLAY = "da120c495df65612cefe4bf40b8bda70452afebd3ca0f09c59568f45e9f74b8b"


def authenticate(out):
    for label, expected in (("screen_lock", DIRECT), ("replay_lock", REPLAY)):
        require(digest(out/(label+".tsv")) == expected, label)
        locked(out, label)


def run(out=OUT):
    authenticate(out)
    measure(out, "audit")


if __name__ == "__main__":
    run()
