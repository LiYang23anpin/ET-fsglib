# ET7 Guide Pool PR Notes

This branch packages the current ET-fsglib guide-pool update for PR review.

Included changes:
- `examples2/run_transit_guide_joint_multiframe_pool_et7.py`
- `examples2/transit_guide_et7_pool.yaml`

Behavioral summary:
- Matching stars are built from the reference top-K per detector.
- Attitude stars are filtered from `matching.matched` with a separate attitude top-K per detector.
- Bright-star attitude exclusion is optional and can be disabled with `null`.

Validation:
- Smoke-tested with the ET7 transit dataset and confirmed 400 attitude stars total across four detectors.