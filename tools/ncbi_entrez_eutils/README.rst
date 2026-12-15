Galaxy NCBI Entrez Tools
========================

This repo requires a readme as administrators should very aware of some
restrictions NCBI places on the use of the Entrez service.

NCBI requests that you please limit large jobs to either weekends or
between 9:00 PM and 5:00 AM Eastern time during weekdays. This is not a
request that the Galaxy tool can easily service, so we've included it in
the disclaimer on every tool quite prominently.

Failure to comply with NCBI's policies may result in an block until
you/the user contacts NCBI and registers the tool ID and their email.

Note that these are *IP* level blocks so the Galaxy tools uses a
concatenation of the administrator's emails, and the user email, in
hopes that NCBI will contact all relevant parties should their system be
abused.

Additionally, since these are IP level blocks, the Galaxy tool author
(@erasche) recommends using the following ``jobs_conf.xml`` snippet in
order to place a system-wide restriction of 1 concurrent Entrez job
amongst all users.

.. code:: xml

    <destination id="entrez" runner="local">
    </destination>
    <limit type="concurrent_jobs" id="entrez">1</limit>
    <tools>
      <tool id="ncbi.eutils.efetch" destination="entrez" />
      <tool id="ncbi.eutils.esearch" destination="entrez" />
      <tool id="ncbi.eutils.epost" destination="entrez" />
      <tool id="ncbi.eutils.elink" destination="entrez" />
      <tool id="ncbi.eutils.einfo" destination="entrez" />
      <tool id="ncbi.eutils.esummary" destination="entrez" />
    </tools>

Testing
-------

The tests contact NCBI directly, so they need network access and they can
break when NCBI changes its data rather than when the wrapper changes.

ELink is the sensitive part: NCBI retires link names from time to time, and
``einfo`` keeps advertising a retired name for a while, so a name taken from
the option list is not proof that the link still returns anything. Before
re-pointing a test at a different link name, check what ELink actually serves
for a record with ``cmd=acheck`` and confirm the query returns links.

Regenerate the expected outputs with ``planemo test --update_test_data`` when
NCBI's data legitimately moves. The elink tests avoid that by asserting on the
shape of the output - element paths, JSON properties, line and column counts
and numeric patterns - instead of on particular UIDs or whole-file goldens. So
they survive the records changing underneath them, and only need attention when
NCBI changes the response format itself. If you do keep a golden, remember the
``neighbor_history`` outputs embed a ``WebEnv`` session identifier which differs
on every run, which is why those tests may compare with ``lines_diff="2"``.

