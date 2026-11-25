import requests
import pandas as pd

url = "https://www.bgee.org/sparql/"

query = """
PREFIX orth: <http://purl.org/net/orth#>
PREFIX genex: <http://purl.org/genex#>
PREFIX obo: <http://purl.obolibrary.org/obo/>
PREFIX up: <http://purl.uniprot.org/uniprot/>
PREFIX lscr: <http://purl.org/lscr#>
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>

SELECT DISTINCT ?accession ?anat ?anatName ?taxon
WHERE {
    VALUES ?taxon {
        <http://purl.uniprot.org/taxonomy/9606>
        <http://purl.uniprot.org/taxonomy/10090>
    }

    ?seq a orth:Gene .
    ?seq lscr:xrefUniprot ?protein .
    ?seq genex:isExpressedIn ?anat .

    ?anat a genex:AnatomicalEntity .
    ?anat rdfs:label ?anatName .

    ?seq orth:organism ?organism .
    ?organism obo:RO_0002162 ?taxon .

    BIND(STRAFTER(STR(?protein), "uniprot/") AS ?accession)
}
"""

response = requests.get(
    url,
    params = {"query": query},
    headers = {"Accept": "text/csv"}
)

response.raise_for_status()

with open("Data/uniprot_uberon.tsv", "w") as f:
    f.write(response.text)
