# Vibration trend classifier

![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)
![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ravinza-co/vibration-trend-classifier/rank.svg)
![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ravinza-co/vibration-trend-classifier/reward.svg)

Entry for the make.fun bounty: [Vibration trend classification](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies a vibration trend from a JSON case file (`{"timestamps", "values"}` in `/input/<id>.in`) into one of five labels — sustained_rise, step_stable, spike_recovery, no_change, insufficient_data — with an onset time estimate, written to `/output/<id>.out`. Pure Python standard library, deterministic.

Entry for the make.fun bounty: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08

Method: log-space floor/active separation, glitch removal, BIC model comparison, raw-point onset refinement.
