"""A pair's reasons without the partners they name (`promote.PARTNER_NOTE`)."""

import re


def unnamed(reason: object) -> str | None:
    return (
        None
        if reason is None
        else re.sub(r"; the other variant is [^;]*", "", str(reason))
    )
