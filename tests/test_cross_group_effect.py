import pandas as pd

from experiments import cross_group_effect as cge


def test_run_buses_reads_price_buses_in_order():
    smp = pd.DataFrame(columns=["sample", "lmp_1486", "lmp_1493", "lmp_651", "lmp_818", "lmp_up_1486", "lmp_dn_1486",
                                "shed_mw"])
    assert cge.run_buses(smp) == [1486, 1493, 651, 818]
