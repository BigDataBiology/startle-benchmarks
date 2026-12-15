from bench import datasets, impls, paths


def test_manifest_and_sources_are_consistent():
    genomes = datasets.load_manifest()
    sources = datasets.load_sources()
    ids = {g.genome_id for g in genomes}
    assert ids == {s.genome_id for s in sources}
    for g in genomes:
        files = datasets.genome_files(g.genome_id, sources)
        assert files.genome.is_relative_to(paths.EXTERNAL_DIR)
        assert (files.verified is not None) == g.verified_starts
    for s in sources:
        assert len(s.sha256) == 64, f'{s.genome_id}/{s.role} is not pinned by checksum'


def test_outputs_go_to_generated():
    assert paths.run_output('prodigal', '2.6.3', 'ecoli_k12').is_relative_to(paths.GENERATED_DIR)
    assert paths.BENCH_JUGDIR.is_relative_to(paths.GENERATED_DIR)


def test_impl_registry():
    for name in impls.BENCHMARKED:
        impls.get(name)
    for a, b in impls.COMPARE:
        assert a in impls.BENCHMARKED and b in impls.BENCHMARKED
