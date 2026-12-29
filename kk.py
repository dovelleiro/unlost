import re
import shutil
from pathlib import Path

MODULES_DIR = Path("modules")
DOCS_MODULES_DIR = Path("docs/modules")
WORKFLOW_FILES = [Path("main.nf")] + list(Path("workflows").glob("*.nf"))

TEMPLATE = """# {process_name}

TODO: Add a brief description of what `{process_name}` does.

## Tool & Container
* **Container:** `{container}`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
{inputs_table}

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
{outputs_table}

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include {{ {process_name} }} from '../modules/{module_slug}'

workflow {{
    {process_name} (
        // TODO: add input channels
    )
}}
```
"""


def extract_block(text: str, block_name: str) -> list[str]:
    """Extracts lines inside a Nextflow process block (e.g., input: or output:)."""
    match = re.search(rf"\b{block_name}\s*:\s*\n(.*?)(?=\n\s*(?:output|script|shell|exec|when|\}}))", text, re.S)
    if not match:
        return []
    lines = [line.strip() for line in match.group(1).splitlines() if line.strip() and not line.strip().startswith("//")]
    return lines


def parse_nf(content: str, fallback_name: str) -> dict:
    proc_match = re.search(r"\bprocess\s+([A-Za-z0-9_]+)", content)
    process_name = proc_match.group(1) if proc_match else fallback_name.upper()

    cont_match = re.search(r"""container\s+['"]([^'"]+)['"]""", content)
    container = cont_match.group(1) if cont_match else "TODO: Specify container or conda env"

    raw_inputs = extract_block(content, "input")
    inputs_rows = []
    for line in raw_inputs:
        inputs_rows.append(f"| `{line}` | `channel` | `-` | TODO: Describe input |")
    inputs_table = "\n".join(inputs_rows) if inputs_rows else "| - | - | - | None |"

    raw_outputs = extract_block(content, "output")
    outputs_rows = []
    for line in raw_outputs:
        emit_match = re.search(r"emit:\s*([A-Za-z0-9_]+)", line)
        emit_name = emit_match.group(1) if emit_match else "-"
        clean_line = re.sub(r",?\s*emit:\s*[A-Za-z0-9_]+", "", line).strip()
        outputs_rows.append(f"| `{emit_name}` | `{clean_line}` | `-` | TODO: Describe output |")
    outputs_table = "\n".join(outputs_rows) if outputs_rows else "| - | - | - | None |"

    return {
        "process_name": process_name,
        "container": container,
        "inputs_table": inputs_table,
        "outputs_table": outputs_table,
    }


def main():
    DOCS_MODULES_DIR.mkdir(parents=True, exist_ok=True)
    nf_files = sorted(MODULES_DIR.glob("*.nf"))

    if not nf_files:
        print("No flat .nf files found in modules/.")
        return

    migrated_slugs = []

    for nf_path in nf_files:
        slug = nf_path.stem
        target_dir = MODULES_DIR / slug
        target_dir.mkdir(exist_ok=True)

        content = nf_path.read_text(encoding="utf-8")
        meta = parse_nf(content, slug)

        # 1. Move .nf -> modules/<slug>/main.nf
        target_nf = target_dir / "main.nf"
        shutil.move(str(nf_path), str(target_nf))

        # 2. Write modules/<slug>/README.md
        readme_path = target_dir / "README.md"
        readme_path.write_text(
            TEMPLATE.format(module_slug=slug, **meta),
            encoding="utf-8",
        )

        # 3. Write docs/modules/<slug>.md for MkDocs
        doc_wrapper = DOCS_MODULES_DIR / f"{slug}.md"
        doc_wrapper.write_text(f'--8<-- "modules/{slug}/README.md"\n', encoding="utf-8")

        migrated_slugs.append(slug)
        print(f"Migrated: {nf_path.name} -> modules/{slug}/main.nf + README.md")

    # 4. Update include paths in main.nf and workflows/*.nf
    for wf_file in WORKFLOW_FILES:
        if not wf_file.exists():
            continue
        wf_text = wf_file.read_text(encoding="utf-8")
        updated_text = re.sub(
            r"""(from\s+['"][^'"]*modules/[A-Za-z0-9_-]+)\.nf(['"])""",
            r"\1\2",
            wf_text,
        )
        if updated_text != wf_text:
            wf_file.write_text(updated_text, encoding="utf-8")
            print(f"Updated includes in: {wf_file}")

    # 5. Print snippet to paste into mkdocs.yml
    print("\n--- Paste this under 'nav:' in mkdocs.yml ---")
    print("  - Modules:")
    for slug in migrated_slugs:
        print(f"      - {slug}: modules/{slug}.md")


if __name__ == "__main__":
    main()
