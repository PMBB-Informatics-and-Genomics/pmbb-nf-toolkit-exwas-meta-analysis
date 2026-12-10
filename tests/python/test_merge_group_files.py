def test_merge_space_and_tab_files(merge, tmp_path):
    a = tmp_path / 'a.txt'
    b = tmp_path / 'b.txt'
    # SAIGE group files may be space-separated (as in the test-data release) or tab-separated
    a.write_text('G1 var v1 v2\nG1 anno pLoF missense\n')
    b.write_text('G1\tvar\tv2\tv3\nG1\tanno\tsynonymous\tmissense\nG2\tvar\tv9\n')
    joint = merge.merge([a, b])
    # later files win for a shared variant; a var line without anno gives 'other'
    assert joint == {'G1': {'v1': 'pLoF', 'v2': 'synonymous', 'v3': 'missense'}, 'G2': {'v9': 'other'}}
    out = tmp_path / 'joint.txt'
    merge.write(joint, out)
    assert out.read_text().splitlines() == [
        'G1\tvar\tv1\tv2\tv3', 'G1\tanno\tpLoF\tsynonymous\tmissense', 'G2\tvar\tv9', 'G2\tanno\tother']
