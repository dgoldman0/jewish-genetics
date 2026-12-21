"""Stage the separate Genetic Kinship release for the supplemental replay."""
from subprocess import check_call, check_output
from stage import BUILDER, HERE, OUT, REF, ROOT, check, digest, read, save

RELEASE = 'b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31'
SUPPLEMENT = '8dd5b6eec0ba1937976195bffee5c2073888fea1e0291816300a3cb66f94faac'


def package():
    check(digest(HERE/'SUPPLEMENT.md') == SUPPLEMENT, 'supplement')
    repo = ROOT.parent/'genetic-network-discovery'
    git = ['git', '-C', repo]
    check_call(git+['diff', '--quiet', BUILDER, RELEASE, '--', 'genetic_network'])
    names = check_output(git+['ls-tree', '-r', '--name-only', RELEASE, '--', 'genetic_kinship'],
                         text=True).splitlines()
    rows = []
    for name in names:
        if '/tests/' in name or not name.endswith(('.py', '.cpp')):
            continue
        path = REF/name
        data = check_output(git+['show', RELEASE+':'+name])
        path.parent.mkdir(exist_ok=True, parents=True)
        if not path.exists():
            path.write_bytes(data)
        check(path.read_bytes() == data, name)
        rows.append(dict(key=name, source=name, accession=repo.name+' '+RELEASE,
                         size_bytes=str(len(data)), sha256=digest(path)))
    return rows


if __name__ == '__main__':
    rows = package()
    p = OUT/'package.tsv'
    if not p.exists():
        save(p, rows)
    check(read(p) == rows, 'package manifest')
    print(len(rows), digest(p))
