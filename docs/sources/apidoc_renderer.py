"""Custom autodoc2 renderer for the top-level API page.

The objects that the `weylchamber` package re-exports are documented on the page of
the submodule that defines them. The page for the package itself only contains
a summary table for the re-exported objects, which links to these pages, and
the list of all submodules. This way, every object is documented exactly once,
and cross-references such as ``{class}`.WeylChamber` `` are unambiguous.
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
            items = self._get_reexported(item, type_)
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
        yield from sorted(
            module["full_name"]
            for module in modules
            if not module["full_name"].split(".")[-1].startswith("_")
        )
        yield from ["```", ""]

    def _get_reexported(self, item: ItemData, type_: str) -> list[ItemData]:
        """The objects of the given type in the package's `__all__`.

        This includes objects that have the same name as the submodule that
        defines them, which `self.get_children` drops as ambiguous.
        """
        items = {
            child["full_name"].split(".")[-1]: child
            for child in self.get_children(item, {type_})
        }
        for name in item.get("all") or []:
            child = self._db.get_item(f"{item['full_name']}.{name}.{name}")
            if child is not None and child["type"] == type_:
                items[name] = child
        return [items[name] for name in item["all"] if name in items]

    def render_data(self, item: ItemData):
        """Create the content for a data item.

        For an attribute that is only declared, or that is not set to a
        literal, the value is `None` and should not be shown.
        """
        lines = super().render_data(item)
        value = item.get("value")
        if value is not None and not str(value).endswith("(...)"):
            yield from lines
            return
        for line in lines:
            if line == ":value: >":
                next(lines)  # the line with the actual value
            else:
                yield line
