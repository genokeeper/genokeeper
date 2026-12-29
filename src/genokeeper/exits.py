"""What a command's exit code means, the same for every command (`cli.main` lets no other
one out): docs/stable-interface.md promises it."""

from enum import IntEnum


class Exit(IntEnum):
    DONE = 0  # also when nothing matches
    FAILED = 1  # it tried and failed, or the id asked for is not in the run
    REFUSED = 2  # it did not do it: a wrong option, a missing input; stderr says why
    PARTLY = 3  # some of it is done; the output names what is not
