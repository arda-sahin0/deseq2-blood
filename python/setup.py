"""Only here to check for the compiled library and to mark the wheel as specific to this platform."""
import pathlib

from setuptools import setup
from setuptools.command.bdist_wheel import bdist_wheel

package = pathlib.Path(__file__).parent / "src/deseq2_blood"
if not any(f.suffix in (".so", ".dylib", ".dll") for f in package.iterdir()):
    raise SystemExit("the compiled library is missing: run tools/build_python.sh first")


class PlatformWheel(bdist_wheel):
    def finalize_options(self):
        super().finalize_options()
        self.root_is_pure = False

    def get_tag(self):
        return "py3", "none", super().get_tag()[2]


setup(cmdclass={"bdist_wheel": PlatformWheel})
