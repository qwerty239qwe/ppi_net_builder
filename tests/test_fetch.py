import pytest
import pandas as pd
from unittest.mock import Mock, patch
from ppi_net_builder.src.fetch import _format_req_url, fetch_string_ids, fetch_stringdb, fetch_enrichment_figure, fetch_enrichment


class TestFormatReqUrl:
    """Test cases for URL formatting function."""

    def test_format_req_url_with_version(self):
        """Test URL formatting with specific version."""
        url = _format_req_url(version="12.0", method="network")
        expected = "https://version-12-0.string-db.org/api/tsv-no-header/network"
        assert url == expected

    def test_format_req_url_without_version(self):
        """Test URL formatting without version (uses latest)."""
        url = _format_req_url(version=None, method="enrichment")
        expected = "https://string-db.org/api/tsv-no-header/enrichment"
        assert url == expected

    def test_format_req_url_with_custom_output_format(self):
        """Test URL formatting with custom output format."""
        url = _format_req_url(version="11.5", method="ppi_enrichment", output_format="json")
        expected = "https://version-11-5.string-db.org/api/json/ppi_enrichment"
        assert url == expected


class TestFetchStringIds:
    """Test cases for fetch_string_ids function."""

    @patch('ppi_net_builder.src.fetch.requests.post')
    @patch('ppi_net_builder.src.fetch.tqdm')
    def test_fetch_string_ids_with_existing_file(self, mock_tqdm, mock_post):
        """Test fetch_string_ids with existing annotation file."""
        import tempfile
        import os

        # Create temporary file with existing data
        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
            f.write(",gene_name,STRING_ID,species,species_name,preferred_name,annotation\n")
            f.write("0,BRCA1,9606.ENSP00000471181,9606,Homo sapiens,BRCA1,existing\n")
            temp_file = f.name

        try:
            # Mock tqdm to just pass through the iterable
            mock_tqdm.side_effect = lambda x: x

            # Mock response for new gene (without header, as the function expects data rows)
            mock_response = Mock()
            mock_response.ok = True
            mock_response.text = "TP53\t0\t9606.ENSP00000269305\t9606\tHomo sapiens\tTP53\tnew_annotation"
            mock_post.return_value = mock_response

            genes = ["BRCA1", "TP53"]  # BRCA1 exists, TP53 is new
            result = fetch_string_ids(genes, version="12.0", species_id=9606, file_name=temp_file)

            assert len(result) == 2
            assert "BRCA1" in result["gene_name"].values
            assert "TP53" in result["gene_name"].values

        finally:
            os.unlink(temp_file)


class TestFetchStringdb:
    """Test cases for fetch_stringdb function."""

    def test_invalid_method_raises_assertion_error(self):
        """Test that invalid method raises AssertionError."""
        with pytest.raises(AssertionError):
            fetch_stringdb(["TP53"], method="invalid_method")

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_stringdb_network_method(self, mock_post):
        """Test fetch_stringdb with network method."""
        mock_response = Mock()
        mock_response.ok = True
        mock_response.text = "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tscore\n9606.ENSP00000269305\t9606.ENSP00000471181\tTP53\tBRCA1\t0.9"
        mock_post.return_value = mock_response

        result = fetch_stringdb(["TP53", "BRCA1"], method="network", species_id=9606)

        assert len(result) == 1
        assert result.iloc[0]["stringId_A"] == "9606.ENSP00000269305"
        assert result.iloc[0]["preferredName_A"] == "TP53"
        assert result.iloc[0]["score"] == "0.9"

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_stringdb_image_output(self, mock_post):
        """Test fetch_stringdb with image output."""
        mock_response = Mock()
        mock_response.ok = True
        mock_response.content = b"fake_image_data"
        mock_post.return_value = mock_response

        import tempfile
        with tempfile.NamedTemporaryFile(suffix='.png', delete=False) as f:
            img_file = f.name

        try:
            result = fetch_stringdb(["TP53"], output="image", img_file_name=img_file)

            assert result is None  # Image output returns None

            # Check that file was written
            with open(img_file, 'rb') as f:
                assert f.read() == b"fake_image_data"

        finally:
            import os
            if os.path.exists(img_file):
                os.unlink(img_file)

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_stringdb_failed_request(self, mock_post, capsys):
        """Test fetch_stringdb with failed HTTP request."""
        mock_response = Mock()
        mock_response.ok = False
        mock_response.status_code = 500
        mock_post.return_value = mock_response

        result = fetch_stringdb(["TP53"], method="network")

        captured = capsys.readouterr()
        assert "Request is not successful. Status Code: 500" in captured.out

        # Should return empty DataFrame
        assert len(result) == 0


class TestFetchEnrichment:
    """Test cases for enrichment functions."""

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_enrichment(self, mock_post):
        """Test fetch_enrichment function."""
        mock_response = Mock()
        mock_response.text = "term\tdescription\tFDR\tsignal\tstrength\tgene_count\nGO:0006915\tapoptotic process\t1.23e-15\t45.2\t78.9\t15"
        mock_post.return_value = mock_response

        result = fetch_enrichment(["TP53", "BRCA1"], species_id=9606)

        assert len(result) == 1
        assert result.iloc[0]["term"] == "GO:0006915"
        assert result.iloc[0]["description"] == "apoptotic process"
        assert result.iloc[0]["FDR"] == "1.23e-15"

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_enrichment_figure(self, mock_post):
        """Test fetch_enrichment_figure function."""
        mock_response = Mock()
        mock_response.ok = True
        mock_response.content = b"fake_plot_data"
        mock_post.return_value = mock_response

        import tempfile
        with tempfile.NamedTemporaryFile(suffix='.png', delete=False) as f:
            img_file = f.name

        try:
            result = fetch_enrichment_figure(
                ["TP53"], img_file_name=img_file, category="Process", n_terms=10
            )

            assert result is None  # Figure function returns None

            # Check that file was written
            with open(img_file, 'rb') as f:
                assert f.read() == b"fake_plot_data"

        finally:
            import os
            if os.path.exists(img_file):
                os.unlink(img_file)

    @pytest.mark.parametrize("status_code,body", [
        (404, "Error\tErrorMessage\nnot found\t<p>Sorry, STRING did not find a protein</p>\n"),
        (503, "Service Unavailable"),
    ])
    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_enrichment_failed_request(self, mock_post, status_code, body, capsys):
        """Test that an error response is not returned as enrichment results."""
        mock_post.return_value = Mock(ok=False, status_code=status_code, text=body)

        result = fetch_enrichment(["zz"])

        assert result.empty
        assert f"Status Code: {status_code}" in capsys.readouterr().out

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_fetch_enrichment_figure_failed_request_writes_no_file(self, mock_post, tmp_path):
        """Test that an error body is not saved as an image."""
        mock_post.return_value = Mock(ok=False, status_code=503, content=b"Service Unavailable")
        img_file = tmp_path / "plot.png"

        fetch_enrichment_figure(["TP53"], img_file_name=str(img_file))

        assert not img_file.exists()


def _string_ids_response(url, data):
    """Answer get_string_ids like STRING does: one row per known gene, none for 'unknown'."""
    rows = [f"{gene}\t0\t{data['species']}.{gene}\t{data['species']}\tsp\t{gene}\tann\n"
            for gene in data["identifiers"].split("\r") if gene != "unknown"]
    return Mock(ok=True, status_code=200, text="".join(rows))


class TestFetchStringIdsBatches:
    """Test cases for batching and failed batches in fetch_string_ids."""

    @patch('ppi_net_builder.src.fetch.requests.post')
    def test_failed_batch_warns_with_number_of_genes(self, mock_post):
        """Test that genes lost to a failed request are reported."""
        def fail_first(url, data):
            if mock_post.call_count == 1:
                return Mock(ok=False, status_code=503)
            return _string_ids_response(url, data)
        mock_post.side_effect = fail_first

        with pytest.warns(UserWarning, match="100 genes.*503"):
            result = fetch_string_ids([f"g{i}" for i in range(150)])

        assert len(result) == 50

    @patch('ppi_net_builder.src.fetch.requests.post', side_effect=_string_ids_response)
    def test_no_empty_request_for_exact_multiple_of_batch_size(self, mock_post):
        """Test that a full last batch is not followed by an empty request."""
        result = fetch_string_ids(["a", "b", "c", "d"], batch_size=2)

        assert mock_post.call_count == 2
        assert len(result) == 4

    @patch('ppi_net_builder.src.fetch.requests.post', side_effect=_string_ids_response)
    def test_no_gene_recognised_returns_empty_table(self, mock_post):
        """Test that STRING's empty 200 response is handled."""
        result = fetch_string_ids(["unknown"])

        assert result.empty
        assert {"gene_name", "STRING_ID"} <= set(result.columns)


@patch('ppi_net_builder.src.fetch.requests.post', side_effect=_string_ids_response)
class TestAnnotationCache:
    """Test cases for reusing the annotation file."""

    def test_same_species_and_version_is_reused(self, mock_post, tmp_path):
        """Test that a second identical call sends no request."""
        path = str(tmp_path / "annot.csv")
        # STRING answers species 562 with taxon 511145, so match on what was asked for
        mock_post.side_effect = lambda url, data: Mock(
            ok=True, text="recA\t0\t511145.b2699\t511145\tEscherichia coli K12\trecA\tann\n")
        fetch_string_ids(["recA"], species_id=562, file_name=path)
        result = fetch_string_ids(["recA"], species_id=562, file_name=path)

        assert mock_post.call_count == 1
        assert result["STRING_ID"].tolist() == ["511145.b2699"]

    @pytest.mark.parametrize("second", [
        {"species_id": 10090, "version": "12.0"},
        {"species_id": 9606, "version": "12.5"},
    ])
    def test_other_species_or_version_is_not_reused(self, mock_post, second, tmp_path):
        """Test that IDs cached for one species/version are not returned for another."""
        path = str(tmp_path / "annot.csv")
        fetch_string_ids(["TP53"], species_id=9606, version="12.0", file_name=path)
        result = fetch_string_ids(["TP53"], file_name=path, **second)
        assert mock_post.call_count == 2
        assert result["STRING_ID"].tolist() == [f"{second['species_id']}.TP53"]

        # The first species/version must still be in the file
        first = fetch_string_ids(["TP53"], species_id=9606, version="12.0", file_name=path)
        assert mock_post.call_count == 2
        assert first["STRING_ID"].tolist() == ["9606.TP53"]

    def test_file_from_older_release(self, mock_post, tmp_path):
        """Test that files without the species/version columns work for the species they hold."""
        path = tmp_path / "annot.csv"
        path.write_text(",gene_name,STRING_ID,species,species_name,preferred_name,annotation\n"
                        "0,TP53,9606.ENSP1,9606,Homo sapiens,TP53,ann\n")

        human = fetch_string_ids(["TP53"], version="12.0", species_id=9606, file_name=str(path))
        assert mock_post.call_count == 0
        assert human["STRING_ID"].tolist() == ["9606.ENSP1"]

        mouse = fetch_string_ids(["TP53"], version="12.0", species_id=10090, file_name=str(path))
        assert mouse["STRING_ID"].tolist() == ["10090.TP53"]

    def test_second_run_with_unrecognised_gene(self, mock_post, tmp_path):
        """Test that a gene STRING doesn't know doesn't break reuse of the file."""
        path = str(tmp_path / "annot.csv")
        fetch_string_ids(["TP53", "unknown"], file_name=path)
        result = fetch_string_ids(["TP53", "unknown"], file_name=path)

        assert result["gene_name"].tolist() == ["TP53"]
