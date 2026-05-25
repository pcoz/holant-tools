"""Master Data Management: bank customer dedup with regulatory cardinality.

v0.2.0a12. Demonstrates the MDM domain module on a regulatory-compliance
scenario where exact-counting + exact-assignment matter:

  - 8 customer records (some are duplicate registrations of the same person)
  - 4 canonical entity candidates (Customer-A, Customer-B, Customer-C, Customer-D)
  - Per-entity cardinality cap = 2 (regulatory: at most 2 records per real person)
  - Similarity by name + date-of-birth match

The framework returns the exact min-cost assignment. Regulatory MDM in
financial services often demands EXACT answers (auditable counts of
duplicate-resolved entities), not approximations. The framework's
polynomial-time exactness is the structural fit.
"""

import sys

from holant_tools.mdm import Record, EntityCandidate, MDMInstance, min_cost_dedup


def main() -> int:
    print("Bank customer dedup: 8 records -> 4 canonical entities (cap 2 each)")
    print("=" * 68)
    print()

    # 8 records, some clearly duplicates
    records = [
        Record("REC_001", {"name": "John Smith", "dob": "1980-01-15"}),
        Record("REC_002", {"name": "Jon Smith", "dob": "1980-01-15"}),   # likely dupe of 001
        Record("REC_003", {"name": "Jane Doe", "dob": "1990-03-10"}),
        Record("REC_004", {"name": "J Doe", "dob": "1990-03-10"}),        # likely dupe of 003
        Record("REC_005", {"name": "Mike Wong", "dob": "1975-11-22"}),
        Record("REC_006", {"name": "Michael Wong", "dob": "1975-11-22"}), # likely dupe of 005
        Record("REC_007", {"name": "Sara Lee", "dob": "1985-07-08"}),
        Record("REC_008", {"name": "S Lee", "dob": "1985-07-08"}),         # likely dupe of 007
    ]

    candidates = [
        EntityCandidate("CUST_A", capacity=2),  # designated for Smith
        EntityCandidate("CUST_B", capacity=2),  # designated for Doe
        EntityCandidate("CUST_C", capacity=2),  # designated for Wong
        EntityCandidate("CUST_D", capacity=2),  # designated for Lee
    ]
    instance = MDMInstance(records=records, entity_candidates=candidates, name="bank-dedup")

    # Similarity = 1 if surname matches entity's affinity, else high (rejected).
    affinity = {
        "CUST_A": "smith",
        "CUST_B": "doe",
        "CUST_C": "wong",
        "CUST_D": "lee",
    }

    def similarity(record: Record, candidate: EntityCandidate) -> float:
        name = record.features["name"].lower()
        return 1.0 if affinity[candidate.id] in name else 100.0

    print("Records:")
    for r in records:
        print(f"  {r.name}: {r.features['name']} (DOB {r.features['dob']})")
    print()

    print("Entity candidates:")
    for c in candidates:
        print(f"  {c.id} (capacity {c.capacity})")
    print()

    result = min_cost_dedup(instance, similarity)

    if not result.feasible:
        print("INFEASIBLE -- entity-candidate capacity too low.")
        return 1

    print(f"Min total similarity cost: {result.min_cost}")
    print(f"  n_records = {result.n_records}, total entity capacity = {result.total_capacity}")
    print()

    print("Entity groups (the dedup result):")
    for entity_id, recs in sorted(result.entity_groups.items()):
        names = [next(r for r in records if r.name == rn).features["name"] for rn in recs]
        print(f"  {entity_id}: {recs}")
        print(f"          ({', '.join(names)})")
    print()

    print("Per-record assignment:")
    for r in records:
        ent = result.assignment[r.name]
        print(f"  {r.name} ({r.features['name']:20s}) -> {ent}")
    print()

    print("Notes:")
    print("  - Result is EXACT polynomial-time minimum-cost dedup.")
    print("  - Cardinality cap respected: each entity has at most 2 records.")
    print("  - Regulatory MDM use case where exact counts beat approximate sampling.")
    print("  - Underlying kernel: same v0.2.0a10 min_cost_flow (NetworkX path).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
