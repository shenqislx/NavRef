# Precise product regression

The compact regression in tests/gnss/precise_products_test.cpp uses actual IGS Final numeric records distributed in the public RTKLIB test dataset:

- [igs15904.sp3](https://github.com/tomojitakasu/RTKLIB/blob/master/test/data/sp3/igs15904.sp3), Git blob 7ab532493ba763351e1f75b76300270b0b6afc89.
- [igs15904.clk](https://github.com/tomojitakasu/RTKLIB/blob/master/test/data/sp3/igs15904.clk), Git blob 0937f5b87841a896fd75de705a9687cd2304cbbf.

Source products are IGS Final, GPS week 1590 day 4 (2010-07-01), IGS05 frame. The test retains 16 SP3 epochs for G12 and the 12 G12 CLK records in the public test excerpt. The SP3 header roster and epoch count are reduced, irrelevant satellite accuracy roster lines omitted, and CLK receiver/satellite roster headers removed; numerical records are unchanged. The legacy CLK lacks explicit time system, so GPS is explicitly assumed using its comment about GPS/IGST alignment. CLK cadence is 300 s in this excerpt and must be enabled in policy. No claim is made that the reduced test file is a complete original IGS product.

The expected off-grid SP3 position is computed independently from direct Lagrange basis weights applied to the 11 rotated nodes, rather than Newton divided differences. CLK reference is the arithmetic midpoint and adjacent-sample slope. This is a genuine-data numerical regression, not an independent precise trajectory or absolute accuracy validation. It checks input handling and interpolation equivalence, not physical orbit/clock truth or datum compatibility. Modern complete CODE/IGS products, independent RTKLIB execution, full multi-day products, velocity/clock-drift truth and final navigation residuals remain future validation. Synthetic tests separately cover analytic orbit derivatives at 300/900 s, compatibility and seam policy, metadata, uncertainty and clock jump behavior.
