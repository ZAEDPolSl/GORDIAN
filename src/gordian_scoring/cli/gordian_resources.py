import argparse
import sys
from gordian_scoring.resources.installer import ResourceInstaller, parse_chromosome_selection


INSTALL_RESOURCE_CHOICES = ["alphamissense", "cadd", "gnomad"]
RESOURCE_CHOICES = INSTALL_RESOURCE_CHOICES + ["lcr", "ensembl"]


def _print_check_results(results: dict):
    for resource_name, result in results.items():
        status = "[✓]" if result["ok"] else "[✗]"
        print(f"{status} {resource_name}: {result['path']}")
        for message in result["messages"]:
            print(f"  - {message}")


def main():
    parser = argparse.ArgumentParser(description="Install and check external GORDIAN resources.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    install_parser = subparsers.add_parser("install", 
                                           help="Download and prepare resources.")
    install_parser.add_argument("--dest", 
                                required=True, 
                                help="Destination directory for resources.")
    install_parser.add_argument("--resources", 
                                nargs="+",
                                required=True,
                                choices=INSTALL_RESOURCE_CHOICES,
                                help="Resources to install.")
    install_parser.add_argument("--chromosomes", 
                                nargs="+", 
                                required=False,
                                help=("Chromosomes to install for GnomAD. Defaults to 1-22 and X. "
                                      "Accepts values such as 1, 1-10, or 3,4,5,X."))
    install_parser.add_argument("--force", 
                                action="store_true",
                                help="Re-download an existing resource file.")
    install_parser.add_argument("--keep-vcf-files", 
                                action="store_true",
                                help="Keep GnomAD source VCF files after TSV preparation.")
    install_parser.add_argument("--source-url", 
                                required=False,
                                help="Override source URL for the selected resource.")
    install_parser.add_argument("--index-url", 
                                required=False,
                                help="Override source URL for the selected resource index.")

    prepare_parser = subparsers.add_parser("prepare", 
                                           help="Prepare manually downloaded resources.")
    prepare_parser.add_argument("--dest", 
                                required=True, 
                                help="Destination directory for resources.")
    prepare_parser.add_argument("--resources", 
                                nargs="+", 
                                required=True,
                                choices=RESOURCE_CHOICES,
                                help="Resources to prepare.")
    prepare_parser.add_argument("--chromosomes", 
                                nargs="+", 
                                required=False,
                                help=("Chromosomes to prepare for GnomAD. If omitted, prepares "
                                      "chromosomes found in the GnomAD resource folder."))
    prepare_parser.add_argument("--force", 
                                action="store_true",
                                help="Re-create existing generated files where applicable.")
    prepare_parser.add_argument("--keep-vcf-files", 
                                action="store_true",
                                help="Keep GnomAD source VCF files after TSV preparation.")

    check_parser = subparsers.add_parser("check", 
                                         help="Check installed resources.")
    check_parser.add_argument("--dest", 
                              required=True, 
                              help="Destination directory for resources.")
    check_parser.add_argument("--resources", 
                              nargs="+", 
                              required=False,
                              default=None,
                              choices=RESOURCE_CHOICES,
                              help="Resources to check. Checks all known resources if omitted.")

    config_parser = subparsers.add_parser("write-config", 
                                          help="Write a resources config block.")
    config_parser.add_argument("--dest", 
                               required=True, 
                               help="Destination directory for resources.")
    config_parser.add_argument("--output", 
                               required=False, 
                               help="Output YAML file.")

    args = parser.parse_args()
    installer = ResourceInstaller(args.dest)

    if args.command == "install":
        chromosomes = parse_chromosome_selection(args.chromosomes) if args.chromosomes else None
        installed = installer.install(
            args.resources,
            force=args.force,
            source_url=args.source_url,
            index_url=args.index_url,
            chromosomes=chromosomes,
            keep_vcf_files=args.keep_vcf_files,
        )
        for resource_name, path in installed.items():
            print(f"[✓] Installed {resource_name}: {path}")
        return

    if args.command == "prepare":
        chromosomes = parse_chromosome_selection(args.chromosomes) if args.chromosomes else None
        prepared = installer.prepare(
            args.resources,
            force=args.force,
            chromosomes=chromosomes,
            keep_vcf_files=args.keep_vcf_files,
        )
        for resource_name, path in prepared.items():
            print(f"[✓] Prepared {resource_name}: {path}")
        return

    if args.command == "check":
        results = installer.check(args.resources)
        _print_check_results(results)
        if not all(result["ok"] for result in results.values()):
            sys.exit(1)
        return

    if args.command == "write-config":
        text = installer.write_config(
            output=args.output,
        )
        if args.output:
            print(f"[✓] Config block written to: {args.output}")
        else:
            print(text)
        return


if __name__ == "__main__":
    main()
