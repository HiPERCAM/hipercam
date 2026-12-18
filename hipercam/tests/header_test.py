"""Tests of the Header class."""

import pytest

from hipercam import Header


@pytest.fixture
def head():
    head = Header()
    head["abc"] = (1.23, "a comment")
    head["NREC"] = (1234, "b comment")
    head["NRC"] = (12345, "b comment")
    return head


def test_getitem(head):
    assert head["NREC"] == 1234


def test_del(head):
    del head["NREC"]
    assert head["NRC"] == 12345
