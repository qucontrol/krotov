"""Custom autodoc2 renderer for the top-level API page.

The objects that the `krotov` package re-exports are documented on the page of
the submodule that defines them. The page for the package itself only contains
a summary table for the re-exported objects, which links to these pages, and
the list of all submodules. This way, every object is documented exactly once,
and cross-references such as ``{class}`.Objective` `` are unambiguous.
"""

from autodoc2.render.myst_ import MystRenderer
from autodoc2.utils import ItemData


class Renderer(MystRenderer):
    """MyST renderer with a custom page for the top-level package."""

    def render_package(self, item: ItemData):
        """Create the content for the top-level package."""
        full_name = item["full_name"]
        if "." in full_name:  # submodules are rendered like packages
            yield from super().render_package(item)
            return

        yield from ["# API", "", f"```{{py:module}} {full_name}", "```", ""]
        yield f"```{{autodoc2-docstring}} {full_name}"
        if parser_name := self.get_doc_parser(full_name):
            yield f":parser: {parser_name}"
        yield from [":allowtitles:", "```", ""]

        for heading, type_ in [
            ("Classes", "class"),
            ("Functions", "function"),
        ]:
            items = list(self.get_children(item, {type_}))
            if items:
                yield from [f"## {heading}", ""]
                yield from self.generate_summary(
                    items,
                    alias={
                        i["full_name"]: i["full_name"].split(".")[-1]
                        for i in items
                    },
                )
                yield ""

        yield from ["## Submodules", "", "```{toctree}", ":maxdepth: 1", ""]
        # Not `self.get_children`, which is limited to the package's `__all__`
        modules = self._db.get_children(full_name, {"module"})
        yield from sorted(module["full_name"] for module in modules)
        yield from ["```", ""]

    def render_data(self, item: ItemData):
        """Create the content for a data item.

        For an attribute that is only declared, or that is not set to a
        literal, the value is `None` and should not be shown.
        """
        lines = super().render_data(item)
        if item.get("value") is not None:
            yield from lines
            return
        for line in lines:
            if line == ":value: >":
                next(lines)  # the line with the actual value
            else:
                yield line
