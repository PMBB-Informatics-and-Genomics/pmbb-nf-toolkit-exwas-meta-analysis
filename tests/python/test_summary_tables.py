def test_sizes_rounds_and_labels_test_type(tables, tmp_path):
    r = tmp_path / 'ALL.P1.meta_regions.Ns.txt'
    s = tmp_path / 'ALL.P1.meta_singles.Ns.txt'
    r.write_text('col_name\tvalue\nPHENO\tP1\nANALYSIS\tALL\nN_Samples\t1920.4\nN_Cases\t1200.0\nN_Controls\t4800.0\n')
    s.write_text('col_name\tvalue\nPHENO\tP1\nANALYSIS\tALL\nN_Samples\t6000.0\nN_Cases\t\nN_Controls\t\n')
    df = tables.sizes([s, r])
    assert df['TEST_TYPE'].tolist() == ['regions', 'singles']
    assert df['N_Samples'].tolist() == [1920, 6000]
    assert df['N_Cases'].isna().tolist() == [False, True]
