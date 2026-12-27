"""Invented karyotype documents, as the Task `karyotype` writes them."""

AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
UNCLEAR = "not_confident"


def karyotype(sexes="XX", name=None, **copies):
    """Every autosome has two copies, except for those in `copies`. A number that is not whole, such as 2.4, is unclear, and None was not measured.

    `sexes` is the sex chromosomes, or "not_confident". `name` is there for a test that needs a name that the Task would not write.
    """
    measured = dict.fromkeys(AUTOSOMES, 2)
    measured |= {f"chr{sex}": sexes.count(sex) if sexes != UNCLEAR else 1.5 for sex in "XY"} | copies
    whole = {chromosome: None if number is None or number != int(number) else int(number) for chromosome, number in measured.items()}
    if whole["chrX"] is None or whole["chrY"] is None:
        sexes = UNCLEAR
    if name is None:
        name = UNCLEAR if None in whole.values() else described(whole, sexes)
    return {"schema_version": 1, "karyotype": name, "sex_chromosomes": sexes, "reason": "It is not clear." if UNCLEAR in (name, sexes) else None, "autosome_depth": 30, "chromosomes": [
        {"chromosome": chromosome, "depth": 15 * (number or 0), "bins": 30, "copies": number, "low_copies": number and number - 0.1, "high_copies": number and number + 0.1,
         "whole_copies": whole[chromosome]} for chromosome, number in measured.items()]}


def described(whole, sexes):
    changes = [f"{'+' if whole[chromosome] > 2 else '-'}{chromosome[3:]}" for chromosome in AUTOSOMES for _ in range(abs(whole[chromosome] - 2))]
    return ",".join([str(sum(whole.values())), sexes, *changes])
