import subprocess
import sys
from pathlib import Path


# Species that NCBI documents under another organism group, and common
# species belonging to genus-level groups.
ALIASES = {
    "acinetobacter calcoaceticus": "Acinetobacter_baumannii",
    "campylobacter coli": "Campylobacter",
    "campylobacter jejuni": "Campylobacter",
    "clostridium difficile": "Clostridioides_difficile",
    "enterococcus hirae": "Enterococcus_faecium",
    "escherichia coli": "Escherichia",
    "klebsiella aerogenes": "Klebsiella_pneumoniae",
    "klebsiella quasipneumoniae": "Klebsiella_pneumoniae",
    "klebsiella variicola": "Klebsiella_pneumoniae",
    "salmonella bongori": "Salmonella",
    "salmonella enterica": "Salmonella",
    "shigella": "Escherichia",
    "shigella boydii": "Escherichia",
    "shigella dysenteriae": "Escherichia",
    "shigella flexneri": "Escherichia",
    "shigella sonnei": "Escherichia",
    "streptococcus mitis": "Streptococcus_pneumoniae",
}


def resolve_organism(name, groups):
    words = name.casefold().replace("_", " ").replace(".", ". ").split()
    if not words:
        return ""

    aliases = {group.casefold().replace("_", " "): group for group in groups}
    for alias, group in ALIASES.items():
        if group in groups:
            aliases.setdefault(alias, group)

    species = " ".join(words[:2])
    if species in aliases:
        return aliases[species]

    genus = words[0].rstrip(".")
    if len(genus) == 1 and len(words) >= 2:
        matches = {
            group for alias, group in aliases.items()
            if alias.split()[0].startswith(genus) and alias.split()[1:] == [words[1]]
        }
        return matches.pop() if len(matches) == 1 else ""

    return aliases.get(genus, "")


def main():
    database, organism_file = sys.argv[1:]
    names = [name.strip() for name in Path(organism_file).read_text(encoding="utf-8-sig", errors="replace").splitlines() if name.strip()]
    if len(names) != 1:
        return

    output = subprocess.check_output(
        ["amrfinder", "--database", database, "--list_organisms", "--quiet"], text=True
    )
    prefix = "Available --organism options: "
    for line in output.splitlines():
        if line.startswith(prefix):
            print(resolve_organism(names[0], line[len(prefix):].split(", ")))
            return
    raise RuntimeError("Could not read the supported AMRFinderPlus organism groups")


if __name__ == "__main__":
    main()
