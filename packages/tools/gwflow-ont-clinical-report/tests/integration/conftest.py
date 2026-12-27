import pytest
import review_files
from review_documents import Sample


@pytest.fixture(scope="session")
def sample(runtime_image, tmp_path_factory):
    """Create an invented sample in a directory of its own. See tests/review_documents.py."""
    return lambda *args, **options: Sample(tmp_path_factory.mktemp("sample") / "files", runtime_image("gwflow-ont-clinical-report"), *args, **options)


@pytest.fixture(scope="session")
def with_parents(sample):
    invented = review_files.normal()
    ranked = review_files.ranking(invented, parents={"compared": ["mother", "father"], "limitations": review_files.LIMITS_OF_FAMILY})
    return sample(invented, parents=True, ranked=ranked, more=review_files.family_results())


@pytest.fixture(scope="session")
def alone(sample):
    """A sample without parents in the run manifest."""
    return sample(review_files.normal(with_parents=False))


@pytest.fixture(scope="session")
def empty(sample):
    """A sample without any candidate."""
    return sample(review_files.nothing(), reads=False)


@pytest.fixture(scope="session")
def hostile(sample):
    return sample(review_files.hostile())
