"""Command-line workflows for the spectral model."""
import argparse
from pathlib import Path
import sysconfig
from . import __version__


def presets():
    checkout = Path(__file__).resolve().parents[1]/"configs"
    if (checkout/"PAPER_ABPC.json").is_file():
        return checkout
    return Path(sysconfig.get_path("data"))/"share/evolutionary-metabolism-engine/configs"


def config_path(value):
    path = Path(value).expanduser()
    if path.is_file():
        return path.resolve()
    for folder in (presets(), presets()/"article_validation_inputs", presets()/"classic"):
        if (folder/path).is_file():
            return folder/path
    raise FileNotFoundError(f"Configuration not found: {value}. Use 'eme list' to see examples.")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="eme", description=__doc__)
    parser.add_argument("--version",action="version",version=__version__)
    sub = parser.add_subparsers(dest="command",required=True)
    sub.add_parser("list",help="List example and article configurations")
    for command,help_text in [("check","Validate a configuration and its reconstructed initial state"),
                              ("run","Integrate a configured model"),
                              ("project","Analyze initial modes without integrating")]:
        p=sub.add_parser(command,help=help_text)
        p.add_argument("config",help="JSON path or bundled example filename")
        if command!="check":
            p.add_argument("--output",type=Path,help="Run directory or projection parent directory")
        if command=="run":
            p.add_argument("--no-view",action="store_true",help="Skip trajectory graphics")
        if command=="project":
            p.add_argument("--no-png",action="store_true",help="Write numerical tables and JSON only")
    p=sub.add_parser("view",help="Render an existing trajectory archive")
    p.add_argument("archive",type=Path)
    p.add_argument("--points",type=int,default=65)
    p.add_argument("--stride",type=int,default=1)
    p.add_argument("--html-only",action="store_true")
    p=sub.add_parser("report",help="Write a single-run population report (requires the reports extra)")
    p.add_argument("archive",type=Path)
    p.add_argument("--output",type=Path)
    p=sub.add_parser("validate",help="Run the article validation batch or a short smoke check")
    p.add_argument("--smoke",action="store_true",help="Run one baseline to t=0.2")
    p.add_argument("--output",type=Path,default=Path("results/article_validation"))
    p=sub.add_parser("analyze",help="Summarize a directory of existing article validation runs")
    p.add_argument("archive",type=Path)
    p.add_argument("--output",type=Path,default=Path("results/article_validation_summary"))
    p.add_argument("--end",type=float,default=100)
    args=parser.parse_args(argv)
    if args.command=="list":
        for f in sorted(presets().rglob("*.json")):
            print(f.relative_to(presets()))
        return 0
    if args.command in ("run","project","check"):
        from eme.config import load_settings,run
        path=config_path(args.config)
        if args.command=="run":
            print(run(path,output=args.output,base_dir=Path.cwd(),visualize=False if args.no_view else None))
        elif args.command=="project":
            from eme.projection import project
            print(project(path,args.output,base_dir=Path.cwd(),png=not args.no_png))
        else:
            from .engine import initial
            from .numerics import Basis
            cfg,_,_=load_settings(path)
            b=Basis(cfg)
            rows=initial(cfg,b,cfg["POPULATIONS"])
            print(f"{path.name}: {b.d}D, K={b.K}, {rows.shape[0]} fields, {rows.size} coefficients")
    elif args.command=="view":
        from eme.visualization import render
        print(render(args.archive,args.points,8,"visualization",FRAME_STRIDE=args.stride,
                     EXPORT_SUMMARY_PNG=not args.html_only,EXPORT_PNG_FRAMES=not args.html_only))
    elif args.command=="report":
        import GENERATE_POPULATION_REPORT as report
        report.INPUT_RUN_DIR=args.archive
        report.SINGLE_OUTPUT_DIR=args.output
        report.main_single()
    elif args.command=="validate":
        from RUN_ARTICLE_VALIDATION import main as validate
        jobs=validate(inputs=presets()/"article_validation_inputs",out=args.output,
                      end=.2 if args.smoke else None,quick=args.smoke,
                      summary=args.output.parent/(args.output.name+"_summary"))
        return int(any(j["status"] not in ("completed","skipped_verified") for j in jobs))
    elif args.command=="analyze":
        from ANALYZE_ARTICLE_VALIDATION import analyze
        analyze(args.archive,args.output,args.end)
    return 0
