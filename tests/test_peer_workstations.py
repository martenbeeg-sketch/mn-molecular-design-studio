"""Independent installations, simulated network partitions, and rejoining peers.

These tests use real local account databases, synchronization stores and HTTP
routes. Scientific execution is replaced with a recorded submission.
"""
from __future__ import annotations

import copy
import hashlib
import json
import threading
import uuid
from contextlib import contextmanager
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from mn_molecular_design_studio import auth, workspace
from mn_molecular_design_studio.cluster import config, service, transport
from mn_molecular_design_studio.cluster.agent import Agent
from mn_molecular_design_studio.cluster.replication import Replica, _changed_peer_jobs, capture_identity, sync_peer
from mn_molecular_design_studio.cluster.store import Store

PASSWORD = 'a-long-local-password'
NEW_PASSWORD = 'another-local-password'
SNAPSHOT = {'accept_jobs':True, 'scheduler_online':True, 'storage_available':True,
            'images':{},'references':{},'code_revision':'test',
            'resources':{'free_gpus':[],'cpu_free':16,'ram_available_gb':64,'scratch_free_gb':100}}
NEEDS = {'gpu_count':0,'cpu_threads':1,'code_revision':'test','images':{},'references':[]}


@pytest.fixture
def peers(monkeypatch, tmp_path):
    nodes = [{'id':str(uuid.uuid4()),'name':name,'token':uuid.uuid4().hex+uuid.uuid4().hex,'url':f'http://node-{i}.test:8766'} for i,name in enumerate(('pc002975','4032','4033'))]

    @contextmanager
    def on(index):
        root = tmp_path/str(index)
        with monkeypatch.context() as mp:
            for key,value in {
                'MDS_CLUSTER_HOME':root/'cluster', 'MN_MOLECULAR_DESIGN_STUDIO_HOME':root/'studio',
                'MN_MOLECULAR_DESIGN_STUDIO_APP_HOME':root/'studio','MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR':root/'runs',
                'MN_MOLECULAR_DESIGN_STUDIO_REFERENCE_DIR':root/'references',
                'MN_MOLECULAR_DESIGN_STUDIO_RESULTS_PARENT':root/'results',
                'MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE':'production',
            }.items():
                mp.setenv(key,str(value))
            yield
    for i,node in enumerate(nodes):
        with on(i):
            workspace.ensure_studio_workspace()
            (config.home()/'node-id').write_text(node['id'])
            config.save({'mode':'peer','name':node['name'],'node_token':node['token'],'coordinator_url':node['url'],
                         'default_placement':'auto','peers':[{'id':p['id'],'name':p['name'],'url':p['url']} for p in nodes if p!=node]})
            with Store().connect() as db:
                for p in nodes:
                    db.execute('INSERT INTO nodes(id,name,token_hash) VALUES (?,?,?)',(p['id'],p['name'],hashlib.sha256(p['token'].encode()).hexdigest()))
            Store().heartbeat(node['id'],copy.deepcopy(SNAPSHOT),[])
    return nodes,on


def transfer(on, source, target):
    with on(source):
        replica=Replica()
        pages=[]; since=0
        while True:
            page=replica.export(since)
            pages.extend(page['records']); since=page['cursor']
            if not page['more']:
                break
    with on(target):
        for index in range(0,len(pages),500):
            Replica().receive(pages[index:index+500])
        Replica().retry_conflicts()
    return pages


def account(on):
    with on(0):
        user=auth.create_initial_admin('scientist','Scientist',PASSWORD)
        project=workspace.create_project('Experiment',owner_id=user['id'])
    return user,project


def network(peers, monkeypatch, offline):
    nodes,on=peers
    from mn_molecular_design_studio import api
    def request(path,payload=None,*,base_url=None,token='',method='GET',raw=False,**kwargs):
        address=base_url or transport._command_server.get() or config.load()['coordinator_url']
        index=next(i for i,p in enumerate(nodes) if p['url']==address)
        if index in offline:
            raise transport.ClusterUnavailable('Simulated disconnected workstation')
        with on(index):
            with TestClient(api.app) as client:
                response=client.request(method,path,json=payload,headers={'Authorization':'Bearer '+token})
        if response.status_code>=400:
            if response.status_code in {401,403,404,409,422}:
                raise ValueError(response.text)
            raise transport.ClusterUnavailable(response.text)
        return response.content if raw else response.json()
    monkeypatch.setattr(transport,'request',request)


def test_login_project_creation_and_local_submission_work_without_any_peer(peers,monkeypatch):
    nodes,on=peers
    user,project=account(on)
    transfer(on,0,1)
    def no_network(*a,**k):
        raise AssertionError('Local operation attempted to use a remote service')
    monkeypatch.setattr(transport,'request',no_network)
    monkeypatch.setattr(service,'schema_check',lambda *a,**k:None)
    from mn_molecular_design_studio.cluster import capabilities
    monkeypatch.setattr(capabilities,'requirements',lambda *a,**k:NEEDS)
    with on(1):
        logged_in,token,_=auth.authenticate('scientist',PASSWORD)
        assert logged_in['id']==user['id']
        assert auth.resolve_session(token)['id']==user['id']
        local_project=workspace.create_project('Created while disconnected',owner_id=user['id'])
        payload={'schema_version':1,'workflow':'analysis.ipsae','parameters':{},'project_id':local_project['id'],
                 'execution':{'placement':'local','idempotency_key':'offline-request'}}
        result=service.submit_from_api(payload,logged_in,request_dir=config.home(),token=token,authorize_path=lambda p:None)
        repeated=service.submit_from_api(payload,logged_in,request_dir=config.home(),token=token,authorize_path=lambda p:None)
        assert result['job']['cluster_job_id']==repeated['job']['cluster_job_id']
        assert result['job']['node_id']==nodes[1]['id']
        assert workspace.validate_project_id(project['id'])==project['id']


def test_explicit_local_pipeline_runs_on_peer_with_its_local_inputs(peers, monkeypatch):
    _nodes, on = peers
    with on(1):
        monkeypatch.setattr(Agent, 'storage_online', lambda self: True)
        request = {
            'graph': {'template_id': 'unidock_active_learning'},
            'execution': {'placement': 'local', 'idempotency_key': 'local-active-pipeline'},
        }

        # The parent controller must execute where its library and receptor
        # live. Its active-docking node performs the separate worker fan-out.
        result = service.submit_from_api(
            request, {'id': 'user', 'role': 'admin'}, request_dir=config.home(),
            token='', authorize_path=lambda _path: None, kind='pipeline',
        )

    assert result is None


def test_two_peers_exchange_projects_and_accounts_while_primary_is_offline(peers,monkeypatch):
    nodes,on=peers
    user,project=account(on)
    transfer(on,0,1); transfer(on,0,2)
    with on(2):
        _,old_session,_=auth.authenticate('scientist',PASSWORD)
    with on(1):
        project2=workspace.create_project('Created on 4032',owner_id=user['id'])
        auth.change_password(user['id'],NEW_PASSWORD,current_password=PASSWORD)
    network(peers,monkeypatch,{0})
    with on(1):
        sync_peer(config.load()['peers'][1],copy.deepcopy(SNAPSHOT))
    with on(2):
        assert auth.authenticate('scientist',NEW_PASSWORD)[0]['id']==user['id']
        assert auth.resolve_session(old_session) is None
        assert workspace.validate_project_id(project2['id'])==project2['id']
        assert {n['name']:n['availability'] for n in Store().nodes()}['4032']=='online'
    # The original workstation catches up from either surviving peer.
    transfer(on,2,0)
    with on(0):
        assert auth.authenticate('scientist',NEW_PASSWORD)[0]['id']==user['id']
        assert workspace.validate_project_id(project2['id'])==project2['id']


def test_concurrent_project_edits_converge_without_using_wall_clock(peers):
    _,on=peers
    user,project=account(on)
    transfer(on,0,1); transfer(on,0,2)
    for i in (1,2):
        with on(i):
            org=workspace.load_organization()
            org['projects'][0]['description']=f'edited on {i}'
            workspace.save_organization(org)
    transfer(on,1,2); transfer(on,2,1); transfer(on,2,0)
    descriptions=[]
    for i in range(3):
        with on(i):
            descriptions.append(workspace.load_organization()['projects'][0]['description'])
    assert len(set(descriptions))==1


def test_openmm_protocol_catalog_syncs_private_and_shared_versions_across_three_peers(peers, monkeypatch):
    from streamlit.testing.v1 import AppTest

    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import (
        ROE_BROOKS, make_recipe_version, roe_brooks_recipe,
    )
    from mn_molecular_design_studio.cluster.replication import OPENMM_PROTOCOL_FEATURE, OPENMM_PROTOCOL_KIND
    from mn_molecular_design_studio.openmm_protocol_library import (
        migrate_legacy_openmm_protocols, openmm_protocol_catalog, publish_openmm_protocol, save_openmm_protocol,
    )
    from mn_molecular_design_studio.runtime import app_home

    nodes, on = peers
    with on(0):
        admin = auth.create_initial_admin("research_instructor", "Research Instructor", PASSWORD)
        student = auth.create_user("student", "Student", PASSWORD, actor=admin)
        private_one = make_recipe_version(uuid.uuid4().hex, 1, "Personal Roe–Brooks", roe_brooks_recipe())
        legacy = app_home() / "users" / student["id"] / "openmm-protocols" / (private_one["id"] + ".json")
        legacy.parent.mkdir(parents=True, exist_ok=True)
        legacy.write_text(json.dumps({"versions": [private_one]}))
        shared_one = publish_openmm_protocol(admin, "Shared Roe–Brooks", roe_brooks_recipe(), base=ROE_BROOKS)
        assert openmm_protocol_catalog(student["id"]) == ([shared_one], [private_one])
        assert migrate_legacy_openmm_protocols() == 0
        assert legacy.is_file()
    network(peers, monkeypatch, set())
    current_request = transport.request

    def previous_release(path, payload=None, **options):
        response = current_request(path, payload, **options)
        if path.endswith("/peer/hello"):
            response["replication_features"].remove(OPENMM_PROTOCOL_FEATURE)
        if path.endswith("/peer/records") and payload:
            assert all(record["kind"] != OPENMM_PROTOCOL_KIND for record in payload["records"])
        return response

    with monkeypatch.context() as older:
        older.setattr(transport, "request", previous_release)
        with on(0):
            sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
    with on(1):
        assert openmm_protocol_catalog(student["id"]) == ([], [])
    with on(0):
        sync_peer(nodes[1], copy.deepcopy(SNAPSHOT))
    with on(1):
        assert openmm_protocol_catalog(student["id"]) == ([shared_one], [private_one])
        assert openmm_protocol_catalog(admin["id"]) == ([shared_one], [])
        changed = roe_brooks_recipe()
        changed["stages"][6]["steps"] = 7500
        private_two = save_openmm_protocol(student["id"], private_one["name"], changed, previous=private_one)
        shared_two = publish_openmm_protocol(admin, shared_one["name"], changed, base=ROE_BROOKS, previous=shared_one)
        assert shared_two["version"] == private_two["version"] == 2
        sync_peer(nodes[2], copy.deepcopy(SNAPSHOT))
    with on(2):
        assert openmm_protocol_catalog(student["id"], include_history=True) == (
            [shared_two, shared_one], [private_two, private_one],
        )
        assert openmm_protocol_catalog(admin["id"]) == ([shared_two], [])
        app = AppTest.from_string(f"""
import streamlit as st
from mn_molecular_design_studio.openmm_protocol_ui import render_openmm_protocol
st.session_state["selected"] = render_openmm_protocol("current_staged", key="protocol", owner_id={student["id"]!r})
""").run()
        assert not app.exception
        assert "Shared Roe–Brooks · v2 · Shared" in app.selectbox(key="protocol").options
        app.selectbox(key="protocol").set_value(private_two["revision"]).run()
        assert app.session_state["selected"] == (ROE_BROOKS, private_two)
        sync_peer(nodes[0], copy.deepcopy(SNAPSHOT))
    with on(0):
        assert openmm_protocol_catalog(student["id"]) == ([shared_two], [private_two])


def test_openmm_protocol_versions_survive_concurrent_saves_and_reject_wrong_scope(peers):
    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.openmm_protocols import roe_brooks_recipe
    from mn_molecular_design_studio.openmm_protocol_library import (
        RECORD_KIND, list_openmm_protocols, list_shared_openmm_protocols, save_openmm_protocol,
    )

    _, on = peers
    owner, _ = account(on)
    with on(0):
        original = save_openmm_protocol(owner["id"], "Concurrent protocol", roe_brooks_recipe())
        pages = Replica().export(include_openmm_protocols=False)
        assert all(record["kind"] != RECORD_KIND for record in pages["records"])
    transfer(on, 0, 1)
    with on(0):
        assert save_openmm_protocol(owner["id"], "Concurrent protocol", roe_brooks_recipe(), previous=original) == original
        recipe = roe_brooks_recipe()
        recipe["stages"][0]["steps"] = 1200
        branch_a = save_openmm_protocol(owner["id"], "Concurrent protocol", recipe, previous=original)
    with on(1):
        recipe = roe_brooks_recipe()
        recipe["stages"][0]["steps"] = 1500
        branch_b = save_openmm_protocol(owner["id"], "Concurrent protocol", recipe, previous=original)
    transfer(on, 0, 1)
    transfer(on, 1, 0)
    for index in (0, 1):
        with on(index):
            assert list_openmm_protocols(owner["id"]) == sorted([branch_a, branch_b], key=lambda record: record["revision"])
    with on(1):
        replica = Replica()
        row = next(record for record in replica.export()["records"] if record["kind"] == RECORD_KIND)
        assert replica.receive([{**row, "key": row["key"].replace(f"private:{owner['id']}:", "shared:")}]) == 0
        assert list_shared_openmm_protocols() == []


def test_membership_revocations_sync_as_tombstones_and_are_not_resurrected(peers):
    _,on=peers
    admin,project=account(on)
    with on(0):
        member=auth.create_user('member','Member',PASSWORD,actor=admin)
        auth.grant_project_access(project['id'],member['id'],actor=admin)
    stale=transfer(on,0,1); transfer(on,0,2)
    with on(1):
        auth.revoke_project_access(project['id'],member['id'],actor=admin)
    transfer(on,1,2); transfer(on,2,0)
    for i in range(3):
        with on(i):
            Replica().receive(stale)
            assert auth.accessible_project_ids(member)==[]


def test_owner_execution_state_outranks_old_origin_placeholders(peers):
    nodes,on=peers
    admin,project=account(on)
    with on(0):
        store=Store(); store.heartbeat(nodes[1]['id'],copy.deepcopy(SNAPSHOT),[])
        request={'kind':'workflow','payload':{'schema_version':1,'workflow':'analysis.ipsae','parameters':{}},'project_id':project['id'],'bundle_id':None}
        job=store.submit(request,NEEDS,admin,origin_node=nodes[0]['id'],placement=nodes[1]['id'])['job']
        Replica().capture_jobs()
    stale=transfer(on,0,1)
    with on(1):
        Store().heartbeat(nodes[1]['id'],copy.deepcopy(SNAPSHOT),[{'cluster_job_id':job['cluster_job_id'],'task_group':'design','run_id':'success',
            'owner_id':admin['id'],'project_id':project['id'],'status':'completed','metrics':{'test_score':1},'run_dir':'/node1/results/design/success'}])
        Replica().capture_jobs()
    transfer(on,1,2); transfer(on,2,0)
    with on(0):
        result=Store().job(job['cluster_job_id'],admin)
        assert result['status']=='completed'
        assert result['node_id']==nodes[1]['id']
        assert result['run_dir'].startswith('cluster://')
        assert result['location']=='/node1/results/design/success'
    with on(2):
        Replica().receive(stale)
        assert Store().job(job['cluster_job_id'],admin)['status']=='completed'
        exported=next(r for r in Replica().export()['records'] if r['kind']=='job')
        spoof=copy.deepcopy(exported); spoof['author']=nodes[2]['id']; spoof['counter']+=100
        Replica().receive([spoof])
        assert Store().job(job['cluster_job_id'],admin)['node_id']==nodes[1]['id']
        with Replica().db() as db:
            assert db.execute('SELECT count(*) FROM conflicts').fetchone()[0]==1


def test_owner_job_deletion_reaches_peers_and_relay_rejects_stale_replay(peers):
    nodes, on = peers
    admin, project = account(on)
    with on(0):
        Store().heartbeat(nodes[0]['id'], copy.deepcopy(SNAPSHOT), [{
            'task_group': 'design', 'run_id': 'finished', 'owner_id': admin['id'],
            'project_id': project['id'], 'status': 'completed',
        }])
        job_id = config.job_id(nodes[0]['id'], 'design/finished')
        Replica().capture_jobs()
    stale = transfer(on, 0, 1)
    transfer(on, 0, 2)
    with on(0):
        Store().purge_metadata(job_id, admin)
        Replica().capture_jobs()
    transfer(on, 0, 1)
    transfer(on, 1, 2)
    for index in (1, 2):
        with on(index):
            with pytest.raises(LookupError):
                Store().job(job_id, admin)
            replica = Replica()
            with replica.db() as connection:
                deletion = dict(connection.execute('SELECT * FROM records WHERE key=?', ('job:' + job_id,)).fetchone())
            replica.receive(stale)
            with pytest.raises(LookupError):
                Store().job(job_id, admin)
            with replica.db() as connection:
                assert dict(connection.execute('SELECT * FROM records WHERE key=?', ('job:' + job_id,)).fetchone()) == deletion


def test_other_workstation_cannot_delete_an_owned_execution(peers):
    nodes, on = peers
    admin, project = account(on)
    with on(0):
        Store().heartbeat(nodes[0]['id'], copy.deepcopy(SNAPSHOT), [{
            'task_group': 'design', 'run_id': 'protected', 'owner_id': admin['id'],
            'project_id': project['id'], 'status': 'completed',
        }])
        job_id = config.job_id(nodes[0]['id'], 'design/protected')
        Replica().capture_jobs()
    records = transfer(on, 0, 2)
    original = next(record for record in records if record['key'] == 'job:' + job_id)
    forged = dict(original, author=nodes[1]['id'], counter=original['counter'] + 100, value=None)
    with on(2):
        assert Replica().receive([forged]) == 0
        assert Store().job(job_id, admin)['node_id'] == nodes[0]['id']
        with Replica().db() as connection:
            assert connection.execute('SELECT count(*) FROM conflicts WHERE key=?', ('job:' + job_id,)).fetchone()[0] == 1


def test_missing_job_history_and_recovery_follow_owner_across_peers(peers):
    from mn_molecular_design_studio.cluster.result_history import fingerprint, replacement, replacements

    nodes, on = peers
    node = nodes[0]["id"]
    shared = {"role": "user", "id": "reader", "project_ids": ["one"]}
    admin = {"role": "admin"}
    old = dict(task_group="analysis", run_id="original", project_id="one", status="completed")
    new = dict(old, run_id="mnligand-new", project_id="two")
    old_ref, new_ref = "analysis/original", "analysis/mnligand-new"
    jid = config.job_id(node, old_ref)
    targets = {old_ref: fingerprint(node, new_ref)}
    with on(0):
        store = Store()
        store.heartbeat(node, SNAPSHOT, [old, new])
        with store.connect() as db:
            before = db.execute("SELECT payload FROM jobs WHERE id=?", (jid,)).fetchone()[0]
        store.heartbeat(node, SNAPSHOT, [], [new_ref], migration_targets=targets)
        assert all("migration_targets" not in peer["snapshot"] for peer in store.nodes())
        with store.connect() as db:
            assert db.execute("SELECT payload FROM jobs WHERE id=?", (jid,)).fetchone()[0] == before
        Replica().capture_jobs()
    transfer(on, 0, 1)
    with on(1):
        store = Store()
        store.heartbeat(node, SNAPSHOT, [])
        job = store.job(jid, shared)
        assert job["status"] == "completed" and job["availability"] == "files_unavailable"
        assert job["migration_target"] == fingerprint(node, new_ref)
        limited = store.search(shared)["items"]
        assert len(limited) == 1 and "mnligand-new" not in json.dumps(limited)
        assert replacement(job, replacements(limited)) is None
        assert replacement(job, replacements(store.search(admin)["items"]))["run_id"] == new["run_id"]
    with on(0):
        Store().heartbeat(node, SNAPSHOT, [], [old_ref, new_ref], migration_targets=targets)
        Replica().capture_jobs()
    transfer(on, 0, 1)
    with on(1):
        recovered = Store().job(jid, shared)
        assert recovered["data_state"] == "present" and "migration_target" not in recovered


def test_job_replication_omits_large_local_request_payload(peers):
    nodes,on=peers
    with on(0):
        request_summary={'inline_structure':'X'*(3*1024*1024)}
        Store().heartbeat(nodes[0]['id'],copy.deepcopy(SNAPSHOT),[{
            'task_group':'validation','run_id':'large-input','owner_id':'','project_id':'',
            'status':'completed','request_summary':request_summary,
        }])
        Replica().capture_jobs()
        exported=next(r for r in Replica().export()['records'] if r['kind']=='job')
        assert 'request_summary' not in exported['value']
        assert len(json.dumps(exported,separators=(',',':'))) < 2*1024*1024
        with Store().connect() as db:
            local=json.loads(db.execute('SELECT payload FROM jobs WHERE local_ref=?',('validation/large-input',)).fetchone()[0])
        assert local['request_summary']==request_summary
        # A legacy replica may already contain a large value from before the
        # compact capture path was deployed; gossip must sanitize it as well.
        with Replica().db() as db:
            Replica()._write(db,'job:legacy-large','job',{
                'cluster_job_id':'legacy-large','request_summary':request_summary,
                'artifacts':[{'relative_path':'artifacts/large.cif','sha256':'x'*64} for _ in range(1000)],
            },author=nodes[0]['id'])
        legacy=next(r for r in Replica().export()['records'] if r['key']=='job:legacy-large')
        assert 'request_summary' not in legacy['value']
        assert 'artifacts' not in legacy['value']
        assert len(json.dumps(legacy,separators=(',',':'))) < 2*1024*1024
    transfer(on,0,1)
    with on(1):
        with Store().connect() as db:
            imported=json.loads(db.execute('SELECT payload FROM jobs WHERE local_ref=?',('validation/large-input',)).fetchone()[0])
        assert 'request_summary' not in imported


def test_legacy_job_payloads_are_compacted_once(peers):
    nodes,on=peers
    with on(0):
        replica=Replica()
        with replica.db() as db:
            replica._write(db,'job:legacy-manifest','job',{
                'cluster_job_id':'legacy-manifest',
                'artifacts':[{'relative_path':'artifacts/large.cif','sha256':'x'*64} for _ in range(100)],
                'request_summary':{'inline_structure':'Y'*10000},
            },author=nodes[0]['id'])
        assert replica.compact_legacy_job_payloads()==1
        with replica.db() as db:
            value=json.loads(db.execute("SELECT value FROM records WHERE key='job:legacy-manifest'").fetchone()[0])
            assert 'artifacts' not in value and 'request_summary' not in value
        assert replica.compact_legacy_job_payloads()==0


def test_stale_job_replication_skips_large_old_payload_before_store_io(peers,monkeypatch):
    nodes,on=peers
    with on(0):
        replica=Replica()
        with replica.db() as db:
            replica._write(db,'job:stale-large','job',{
                'cluster_job_id':'stale-large','local_reference':'design/run',
                'artifacts':[{'relative_path':'artifacts/large.cif'} for _ in range(1000)],
            },author=nodes[0]['id'],counter=100)
        from mn_molecular_design_studio.cluster.store import Store
        monkeypatch.setattr(Store,'__init__',lambda self: None)
        monkeypatch.setattr(Store,'nodes',lambda self: [{'id':node['id']} for node in nodes])
        monkeypatch.setattr(Store,'connect',lambda self: (_ for _ in ()).throw(AssertionError('stale record reached Store I/O')))
        assert replica.receive([{
            'key':'job:stale-large','kind':'job','author':nodes[0]['id'],'counter':99,
            'value':{'cluster_job_id':'stale-large','local_reference':'design/run'},
        }])==0


def test_molecular_replica_page_reuses_connection_and_keeps_rows_atomic(peers, monkeypatch):
    nodes, on = peers
    from mn_molecular_design_studio.molecular_database import MolecularDatabase

    opened = 0
    applied_connections = []
    original_connection = MolecularDatabase.connection

    @contextmanager
    def counted_connection(database):
        nonlocal opened
        opened += 1
        with original_connection(database) as connection:
            yield connection

    def apply(self, kind, key, value, author, *, molecule_connection=None):
        applied_connections.append(molecule_connection)
        with molecule_connection:
            molecule_connection.execute(
                'CREATE TABLE IF NOT EXISTS replication_page_test (key TEXT PRIMARY KEY)'
            )
            molecule_connection.execute(
                'INSERT INTO replication_page_test VALUES (?)', (key,)
            )
            if key.endswith(':reject'):
                raise ValueError('simulated invalid molecular row')

    monkeypatch.setattr(MolecularDatabase, 'connection', counted_connection)
    monkeypatch.setattr(Replica, '_apply', apply)
    with on(1):
        author = nodes[0]['id']
        records = [
            {'key': f'molecule_entry:{author}:group:reject', 'kind': 'molecule_entry',
             'author': author, 'counter': 1, 'value': {}},
            {'key': f'molecule_entry:{author}:group:accept', 'kind': 'molecule_entry',
             'author': author, 'counter': 2, 'value': {}},
        ]
        assert Replica().receive(records) == 1
        assert opened == 1
        assert len(applied_connections) == 2
        assert applied_connections[0] is applied_connections[1]

        database_path = MolecularDatabase().path
        import sqlite3
        with sqlite3.connect(database_path) as connection:
            rows = connection.execute('SELECT key FROM replication_page_test').fetchall()
        assert rows == [(records[1]['key'],)]


def test_agent_starts_when_every_other_machine_and_local_api_are_unavailable(peers,monkeypatch):
    _,on=peers
    def offline(*a,**k):
        raise transport.ClusterUnavailable('offline')
    monkeypatch.setattr(transport,'request',offline)
    monkeypatch.setattr(Agent,'snapshot',lambda self:copy.deepcopy(SNAPSHOT))
    monkeypatch.setattr(Agent,'catalog',lambda self:[])
    monkeypatch.setattr(Agent,'storage_online',lambda self:True)
    with on(1):
        Agent().run(once=True)
        assert Store().nodes()[1:]
        assert json.loads((config.home()/'agent-status.json').read_text())['online']


def test_peer_liveness_pulse_updates_both_sides_without_catalog_sync(peers,monkeypatch):
    nodes,on=peers
    network(peers,monkeypatch,set())
    monkeypatch.setattr(Agent,'snapshot',lambda self, *, cached_reference_hashes_only=False: copy.deepcopy(SNAPSHOT))
    with on(1):
        agent=Agent()
        monkeypatch.setattr(agent,'catalog',lambda:(_ for _ in ()).throw(AssertionError('catalog scan was called')))
        agent.publish_liveness()

        reported={node['id']:node for node in Store().nodes()}
        assert all(reported[node['id']]['availability']=='online' for node in nodes)
        assert all(reported[node['id']]['snapshot']==SNAPSHOT for node in nodes)


def test_tool_preset_edits_reach_an_offline_peer_through_another_peer(peers, monkeypatch):
    from mn_molecular_design_studio.cluster import tool_presets as prefs

    _, on = peers
    offline = {2}
    network(peers, monkeypatch, offline)
    monkeypatch.setattr(Agent, "snapshot", lambda self, **kw: dict(
        SNAPSHOT, preset_revision=prefs.advertised_revision()))
    actor = {"id": "test-admin", "role": "admin"}
    entry = {"name": "Review", "enabled": True, "tiles": [], "nodes": ["results"], "assigned_only": True}
    entry["levels"] = prefs.minimums(entry)
    entry["levels"]["nodes"]["results"] = "Intermediate"
    student = {"id": "test-student", "role": "user"}
    monkeypatch.setattr(auth, "list_users", lambda: [student])
    with on(0):
        initial = prefs.save(actor, "0@", "analysis", entry)
        first = prefs.assign(actor, prefs.revision(initial), student["id"], {
            "level": "Beginner", "presets": ["analysis"], "start": "analysis", "overrides": {"analysis": "Intermediate"},
        })
    with on(1):
        Agent().publish_liveness()
        assert prefs.read() == first
        assert prefs.choices_for(prefs.read(), student).keys() == {"all", "analysis"}
        assert "analysis" not in prefs.choices_for(prefs.read(), {"role": "user", "id": "other"})
    offline.clear()
    offline.add(0)
    with on(2):
        assert prefs.read() == prefs.initial()
        Agent().publish_liveness()
        assert prefs.read() == first
        restored = prefs.save(actor, prefs.revision(first), "analysis", None)
    with on(1):
        Agent().publish_liveness()
        assert prefs.read() == restored
    offline.clear()
    with on(0):
        Agent().publish_liveness()
        assert prefs.read() == restored


def test_access_sync_uses_heartbeat_even_with_empty_catalog_and_offline_peer(peers, monkeypatch):
    from mn_molecular_design_studio.cluster import workstation_access as access

    nodes, on = peers
    offline = {2}
    network(peers, monkeypatch, offline)
    monkeypatch.setattr(Agent, "snapshot", lambda self, **kw: dict(
        SNAPSHOT, access_revision=access.revision(access.read())))
    with on(0):
        payload = {"revision": "0@", "groups": {"Group A": ["member"]},
                   "rules": {n["id"]: {"enabled": True, "groups": ["Group A"]} for n in nodes}}
        v1 = access.save(payload, Store().nodes(), [{"id": "member"}], "admin")
        original = access.read()
    with on(1):
        Agent().publish_liveness()
        assert access.revision(access.read()) == v1
        with pytest.raises(PermissionError):
            access.require_local("other")
        access.require_local("member")
        payload["revision"] = v1
        payload["rules"][nodes[1]["id"]]["enabled"] = False
        v2 = access.save(payload, Store().nodes(), [{"id": "member"}], "admin")
        assert not access.receive({"node_id": nodes[0]["id"], "workstation_access": original})
    with on(0):
        Agent().publish_liveness()
        assert access.revision(access.read()) == v2
    offline.clear()
    with on(2):
        Agent().publish_liveness()
        assert access.revision(access.read()) == v2
        assert not access.permits(access.read(), nodes[1]["id"], "member")


def test_individual_compute_exclusion_reaches_a_rejoining_peer(peers, monkeypatch):
    from mn_molecular_design_studio.cluster import workstation_access as access
    from mn_molecular_design_studio.people_ui import membership_edit

    nodes, on = peers
    users = [{"id": uid, "username": uid} for uid in ("student", "other")]
    offline = {2}
    network(peers, monkeypatch, offline)
    monkeypatch.setattr(Agent, "snapshot", lambda self, **kw: dict(
        SNAPSHOT, access_revision=access.revision(access.read())))
    with on(0):
        report = access.describe(Store().nodes(), users)
        edit = membership_edit(report, "student", [], [nodes[2]["id"]])
        rev = access.save(edit, Store().nodes(), users, "admin")
    with on(1):
        Agent().publish_liveness()
        assert access.revision(access.read()) == rev
        access.require_local("student")
    offline.clear()
    offline.add(0)
    with on(2):
        Agent().publish_liveness()
        assert access.revision(access.read()) == rev
        with pytest.raises(PermissionError):
            access.require_local("student")
        access.require_local("other")


def test_agent_liveness_keeps_pulsing_while_catalog_sync_is_blocked(peers,monkeypatch):
    _,on=peers
    with on(1):
        agent=Agent()
        sync_started=threading.Event()
        release_sync=threading.Event()
        pulses=[]

        def slow_catalog_sync():
            sync_started.set()
            release_sync.wait(2)

        def pulse():
            assert sync_started.wait(1)
            pulses.append(True)
            if len(pulses) == 2:
                agent._stop.set()
                release_sync.set()

        agent.settings=config.load()
        monkeypatch.setattr(agent,'heartbeat',slow_catalog_sync)
        monkeypatch.setattr(agent,'publish_liveness',pulse)
        monkeypatch.setattr(agent,'_heartbeat_interval',lambda:0.01)
        monkeypatch.setattr(agent,'poll',lambda:False)
        monkeypatch.setattr(config,'enabled',lambda:True)
        monkeypatch.setattr('mn_molecular_design_studio.cluster.agent.signal.signal',lambda *a,**k:None)

        agent.run()

        assert len(pulses) >= 2
        assert sync_started.is_set()
        assert release_sync.is_set()


def test_peer_agent_processes_local_queue_and_replays_receipt_without_primary(peers,monkeypatch):
    nodes,on=peers
    admin,project=account(on)
    transfer(on,0,1); transfer(on,0,2)
    network(peers,monkeypatch,{0})
    calls=[]
    def submit(self,command):
        calls.append(command['id'])
        return {'job':{'task_group':'design','run_id':'recorded-submission','run_dir':'/local/results/design/recorded-submission','status':'queued'}}
    monkeypatch.setattr(Agent,'submit',submit)
    with on(1):
        request={'kind':'workflow','payload':{'workflow':'analysis.ipsae'},'project_id':project['id'],'bundle_id':None}
        store=Store()
        result=store.submit(request,NEEDS,admin,origin_node=nodes[1]['id'],placement='local')
        agent=Agent()
        assert agent.poll()
        assert len(calls)==1
        command_id=calls[0]
        # Even a replay after losing a response uses the persisted local receipt.
        response,error=Agent().execute({'id':command_id,'kind':'workflow','job_id':result['job']['cluster_job_id']})
        assert error is None and response['job']['run_id']=='recorded-submission'
        assert len(calls)==1


def test_peer_metadata_routes_require_machine_credentials_and_keep_user_endpoints_private(peers):
    nodes,on=peers
    from mn_molecular_design_studio import api
    with on(1),TestClient(api.app) as client:
        path='/api/v1/cluster/node/peer/records'
        assert client.get(path).status_code==401
        assert client.get(path,headers={'Authorization':'Bearer invented'}).status_code==403
        headers={'Authorization':'Bearer '+nodes[2]['token']}
        assert client.get(path,headers=headers).status_code==200
        assert client.get('/api/v1/cluster/jobs',headers=headers).status_code==401
        response=client.post('/api/v1/cluster/node/peer/hello',headers=headers,json={'node_id':nodes[0]['id'],'snapshot':SNAPSHOT})
        assert response.status_code==403


def test_disabled_molecular_sharing_filters_peer_routes_both_directions(peers):
    nodes,on=peers
    from mn_molecular_design_studio import api
    with on(1):
        config.save({'share_molecular_database':False})
        replica=Replica()
        with replica.db() as db:
            replica._write(db,'molecule_group:private','molecule_group',{'private':True})
            replica._write(db,'complex_review_annotation:private-review','complex_review_annotation',
                           {'status':'Shortlisted for experimental testing'})
            replica._write(db,'project:shared','project',{'name':'shared'})
        headers={'Authorization':'Bearer '+nodes[0]['token']}
        with TestClient(api.app) as client:
            exported=client.get('/api/v1/cluster/node/peer/records?include_molecular=true',headers=headers)
            assert exported.status_code==200
            assert [row['kind'] for row in exported.json()['records']]==['project']
            received=client.post(
                '/api/v1/cluster/node/peer/records',headers=headers,
                json={'records':[
                    {'key':'molecule_group:remote','kind':'molecule_group',
                     'author':nodes[0]['id'],'counter':1,'value':{'remote':True}},
                    {'key':'complex_review_annotation:remote-review','kind':'complex_review_annotation',
                     'author':nodes[0]['id'],'counter':2,'value':{'status':'Shortlisted for experimental testing'}},
                ]},
            )
            assert received.status_code==200 and received.json()['accepted']==0
        with replica.db() as db:
            assert db.execute("SELECT 1 FROM records WHERE key='molecule_group:remote'").fetchone() is None
            assert db.execute("SELECT 1 FROM records WHERE key='complex_review_annotation:remote-review'").fetchone() is None


def test_peer_heartbeat_publishes_changed_jobs_without_waiting_for_replica_cursor(peers):
    nodes,on=peers
    user,project=account(on)
    transfer(on,0,1)
    from mn_molecular_design_studio import api
    job={
        'cluster_job_id':'remote-completed-job', 'task_group':'design', 'run_id':'completed-run',
        'owner_id':user['id'], 'project_id':project['id'], 'tool':'rfd4_proteina',
        'status':'completed', 'candidate_summary':{'status':'complete','candidate_count':1},
        'artifacts':[],
    }
    with on(1),TestClient(api.app) as client:
        response=client.post(
            '/api/v1/cluster/node/peer/hello',
            headers={'Authorization':'Bearer '+nodes[0]['token']},
            json={'node_id':nodes[0]['id'],'snapshot':SNAPSHOT,'jobs':[job]},
        )
        assert response.status_code==200, response.text
        row=Store().job('remote-completed-job',user)
        assert row['status']=='completed'
        assert row['candidate_summary']['candidate_count']==1
        assert row['node_id']==nodes[0]['id']


def test_molecular_database_peer_capture_skips_unchanged_database(monkeypatch, tmp_path):
    from mn_molecular_design_studio.cluster import config
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.molecular_database_peer import capture

    cluster_home = tmp_path / 'cluster'
    cluster_home.mkdir()
    monkeypatch.setattr(config, 'home', lambda: cluster_home)
    database = MolecularDatabase(tmp_path / 'database')
    replica = Replica()
    node_id = str(uuid.uuid4())
    timestamp = '2026-01-01T00:00:00+00:00'

    def add_group(group_id, origin):
        with database.connection() as connection:
            connection.execute(
                'INSERT INTO molecule_groups '
                '(id,name,owner_id,project_id,import_method,origin,schema_json,created_at,updated_at) '
                'VALUES (?,?,?,?,?,?,?,?,?)',
                (group_id, group_id, 'owner', '', 'tool_output', json.dumps(origin), '{}', timestamp, timestamp),
            )

    add_group('local-one', {})

    assert capture(replica, database=database, node_id=node_id) is True
    assert capture(replica, database=database, node_id=node_id) is False
    # Receiving peer-owned library data changes the SQLite files, but must not
    # invalidate the local-source snapshot or trigger a full library rescan.
    add_group('remote-one', {'_replica_node': str(uuid.uuid4()), '_replica_group': 'remote-one'})
    assert capture(replica, database=database, node_id=node_id) is False

    with replica.db() as connection:
        assert connection.execute("SELECT 1 FROM records WHERE key LIKE '%remote-one'").fetchone() is None

    add_group('local-two', {})

    assert capture(replica, database=database, node_id=node_id) is True
    assert capture(replica, database=database, node_id=node_id) is False


def test_shortlist_reviews_replicate_by_stable_structure_identity_and_converge(peers):
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    from mn_molecular_design_studio.molecular_database_peer import capture

    nodes, on = peers
    user, project = account(on)
    with on(0):
        capture_identity()
        source = MolecularDatabase()
        imported = source.import_records(
            user,
            [{"name": "review candidate", "components": [
                {"type": "protein", "chain": "A", "sequence": "ACDEFG"},
            ]}],
            name="Shortlist sync staging", project_id=project["id"], import_method="user_uploads",
        )
        molecule_id = imported["molecule_ids"][0]
        source.attach_structure(
            imported["group_id"], molecule_id,
            {"name": "model.cif", "content": b"data_sync_fixture\\n#\\n", "label": "candidate model"},
            context={"candidate_id": "native-42", "model_id": "boltz2-model-0", "target_chains": ["A"]},
        )
        source_structure = source.list_molecules(user, molecule_ids=[molecule_id])["items"][0]["representations"][0]["id"]
        source.add_observation(
            imported["group_id"], molecule_id, "studio.test-evaluator.v1", "saved-evaluation-1",
            {"interface_fixture_score": 0.75},
            context={"representation_id": source_structure, "candidate_id": "native-42", "method_version": "1"},
        )
        capture(Replica(), database=source, node_id=nodes[0]["id"])
    transfer(on, 0, 1)

    with on(0):
        source = MolecularDatabase()
        source_record = source.list_molecules(user, molecule_ids=[molecule_id])["items"][0]
        assert source_record["representations"][0]["id"] == source_structure
        original_a = source.save_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure,
            status="Shortlisted for experimental testing", note="A: pass recorded; retain for the pilot.",
        )
        capture(Replica(), database=source, node_id=nodes[0]["id"])
    transfer(on, 0, 1)

    with on(1):
        replica = MolecularDatabase()
        record = replica.list_molecules(user, molecule_ids=[molecule_id])["items"][0]
        replica_structure = record["representations"][0]["id"]
        assert replica_structure != source_structure
        assert replica.get_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure,
        )["note"] == "A: pass recorded; retain for the pilot."
        original_b = replica.get_complex_review(user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure)
        revised_b = replica.save_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure, expected_revision=original_b["revision"],
            status="Shortlisted for experimental testing", note="B: rationale revised after construct review.",
        )
        capture(Replica(), database=replica, node_id=nodes[1]["id"])
    transfer(on, 1, 0)
    with on(0):
        received = MolecularDatabase().get_complex_review(user, source_kind="database", subject_id=molecule_id,
            structure_ref=source_structure)
    transfer(on, 1, 0)  # Replayed delivery must preserve the local editor revision too.
    with on(0):
        source = MolecularDatabase()
        saved = source.get_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure,
        )
        assert saved == received
        assert saved["note"] == "B: rationale revised after construct review."
        with pytest.raises(ValueError, match="changed"):
            source.save_complex_review(user, source_kind="database", subject_id=molecule_id,
                structure_ref=source_structure, status="Reviewed", note="Stale open editor from A.",
                expected_revision=original_a["revision"])
        assert source.get_complex_review(user, source_kind="database", subject_id=molecule_id,
            structure_ref=source_structure)["note"] == saved["note"]
        source.save_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure,
            status="Unreviewed", note="", expected_revision=saved["revision"],
        )
        capture(Replica(), database=source, node_id=nodes[0]["id"])
    transfer(on, 0, 1)
    with on(1):
        replica = MolecularDatabase()
        saved = replica.get_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure,
        )
        assert saved["status"] == "Unreviewed" and saved["note"] == ""
        with pytest.raises(ValueError, match="changed"):
            replica.save_complex_review(user, source_kind="database", subject_id=molecule_id,
                structure_ref=replica_structure, status="Reviewed", note="Stale edit after remote clear.",
                expected_revision=revised_b["revision"])
        assert MolecularDatabase().get_complex_review(user, source_kind="database", subject_id=molecule_id,
            structure_ref=replica_structure) == saved
        source_observations = source.list_molecules(user, molecule_ids=[molecule_id])["items"][0]["observations"]
        replica_observations = replica.list_molecules(user, molecule_ids=[molecule_id])["items"][0]["observations"]
        assert len(source_observations) == len(replica_observations) == 1
        assert source_observations[0]["namespace"] == replica_observations[0]["namespace"]
        assert source_observations[0]["metrics"] == replica_observations[0]["metrics"]
        assert source_observations[0]["run_id"] == replica_observations[0]["run_id"] == "saved-evaluation-1"
        with replica.connection() as connection:
            assert connection.execute(
                "SELECT count(*) FROM complex_review_annotations WHERE subject_id=? AND user_id=?",
                (molecule_id, user["id"]),
            ).fetchone()[0] == 1
        stored_observation = replica.list_molecules(user, molecule_ids=[molecule_id])["items"][0]["observations"]
        assert len(stored_observation) == 1 and stored_observation[0]["metrics"] == {"interface_fixture_score": 0.75}

    # Two offline edits from the same synchronized version retain the existing
    # deterministic Lamport winner and leave an inspectable peer conflict.
    with on(0):
        source = MolecularDatabase()
        source.save_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure,
            status="Reviewed", note="Concurrent rationale from A.",
            expected_revision=source.get_complex_review(user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure)["revision"],
        )
        capture(Replica(), database=source, node_id=nodes[0]["id"])
    with on(1):
        replica = MolecularDatabase()
        replica.save_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure,
            status="Not shortlisted for experimental testing", note="Concurrent rationale from B.",
            expected_revision=replica.get_complex_review(user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure)["revision"],
        )
        capture(Replica(), database=replica, node_id=nodes[1]["id"])
    transfer(on, 0, 1)
    transfer(on, 1, 0)
    with on(0):
        source = MolecularDatabase()
        a_value = source.get_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=source_structure,
        )
        with Replica().db() as connection:
            conflict = connection.execute(
                "SELECT error FROM conflicts WHERE key LIKE 'complex_review_annotation:%'",
            ).fetchone()
        assert conflict and "Concurrent shortlist edits" in conflict["error"]
        with Replica().db() as connection:
            value = json.loads(connection.execute(
                "SELECT value FROM records WHERE kind='complex_review_annotation' AND value!='null'"
            ).fetchone()["value"])
        assert {branch["note"] for branch in value["_conflicts"]} >= {
            "Concurrent rationale from A.", "Concurrent rationale from B.",
        }
    with on(1):
        replica = MolecularDatabase()
        b_value = replica.get_complex_review(
            user, source_kind="database", subject_id=molecule_id, structure_ref=replica_structure,
        )
        assert (a_value["status"], a_value["note"]) == (b_value["status"], b_value["note"])
        with Replica().db() as connection:
            conflict = connection.execute(
                "SELECT error FROM conflicts WHERE key LIKE 'complex_review_annotation:%'",
            ).fetchone()
        assert conflict and "Concurrent shortlist edits" in conflict["error"]
        with Replica().db() as connection:
            value = json.loads(connection.execute(
                "SELECT value FROM records WHERE kind='complex_review_annotation' AND value!='null'"
            ).fetchone()["value"])
        assert {branch["note"] for branch in value["_conflicts"]} >= {
            "Concurrent rationale from A.", "Concurrent rationale from B.",
        }


def test_old_peer_export_skips_new_review_record_without_advancing_shared_cursor(peers):
    nodes, on = peers
    with on(0):
        replica = Replica()
        with replica.db() as connection:
            replica._write(
                connection, "complex_review_annotation:stable-review-key", "complex_review_annotation",
                {"status": "Shortlisted for experimental testing"}, author=config.identity(),
            )
        legacy_page = replica.export(0, limit=10, include_review_annotations=False)
        assert not any(item["kind"] == "complex_review_annotation" for item in legacy_page["records"])
        assert legacy_page["cursor"] > 0
        upgraded_page = replica.export(0, limit=10, include_review_annotations=True)
        assert any(item["kind"] == "complex_review_annotation" for item in upgraded_page["records"])

        # A pre-feature client did not send an include flag, so the endpoint
        # defaults to a safe payload; a peer that negotiated the capability can
        # explicitly request the new record kind.
        from mn_molecular_design_studio import api
        headers = {"Authorization": "Bearer " + nodes[1]["token"]}
        with TestClient(api.app) as client:
            legacy_page = client.get("/api/v1/cluster/node/peer/records?include_molecular=true", headers=headers)
            assert legacy_page.status_code == 200
            assert not any(row["kind"] == "complex_review_annotation" for row in legacy_page.json()["records"])
            capable_page = client.get(
                "/api/v1/cluster/node/peer/records?include_molecular=true&include_review_annotations=true",
                headers=headers,
            )
            assert capable_page.status_code == 200
            assert any(row["kind"] == "complex_review_annotation" for row in capable_page.json()["records"])

def test_peer_account_reads_do_not_wait_for_metadata_replication(peers,monkeypatch):
    _,on=peers
    with on(1):
        from mn_molecular_design_studio.cluster import replication

        def lock_must_not_be_used():
            raise AssertionError('Read-only account queries must not acquire the peer replication lock.')

        monkeypatch.setattr(replication,'locked',lock_must_not_be_used)
        assert auth.list_users()==[]


def test_peer_agent_sends_changed_job_rows_to_each_peer(peers,monkeypatch):
    nodes,on=peers
    with on(1):
        row={'cluster_job_id':'changed-job','task_group':'design','run_id':'new-run',
             'owner_id':'owner','project_id':'project','status':'completed','_signature':[1]}
        sent=[]
        monkeypatch.setattr(Agent,'storage_online',lambda self:True)
        monkeypatch.setattr(Agent,'catalog',lambda self:[row])
        monkeypatch.setattr(Agent,'snapshot',lambda self:copy.deepcopy(SNAPSHOT))
        monkeypatch.setattr(Agent,'_reconcile_purged_peer_jobs',lambda self:None)
        monkeypatch.setattr('mn_molecular_design_studio.cluster.replication.sync_peer',
                            lambda peer,snapshot,jobs=None:sent.append((peer['id'],jobs)))
        Agent().peer_heartbeat()
        assert {node_id for node_id,_ in sent}=={nodes[0]['id'],nodes[2]['id']}
        assert all(len(jobs)==1 for _,jobs in sent)
        assert all(jobs[0]['artifacts']==[] and jobs[0]['request_summary']=={} for _,jobs in sent)


def test_peer_agent_restores_local_job_sync_signatures_after_restart(peers):
    nodes,on=peers
    with on(0):
        signature=[11,22,33,44]
        Store().heartbeat(nodes[0]['id'],SNAPSHOT,[{
            'cluster_job_id':'previously-published-job','task_group':'design','run_id':'old-run',
            'owner_id':'owner','project_id':'project','status':'completed','_signature':signature,
        }])
        agent=Agent()
        assert agent._published=={}
        agent._restore_published_signatures(Store())
        assert agent._published=={'design/old-run':tuple(signature)}


def test_peer_heartbeat_publishes_required_weights_before_catalog_scan(peers,monkeypatch):
    nodes,on=peers
    user,project=account(on)
    transfer(on,0,1)
    reference='weights/rfd4.safetensors'
    needs=NEEDS | {'references':[reference]}
    request={'kind':'workflow','payload':{'workflow':'analysis.ipsae','parameters':{}},
             'project_id':project['id'],'bundle_id':None}
    with on(1):
        submitted=Store().submit(request,needs,user,origin_node=nodes[1]['id'],placement='local')['job']
        agent=Agent()

        def snapshot(self):
            return copy.deepcopy(SNAPSHOT) | {
                'references':{path:True for path in self._reference_probes},
            }

        def catalog_after_capabilities(self):
            local=next(node for node in Store().nodes() if node['id']==nodes[1]['id'])
            assert local['snapshot']['references'][reference] is True
            assert Store().job(submitted['cluster_job_id'],user)['status']=='dispatching'
            return []

        monkeypatch.setattr(Agent,'snapshot',snapshot)
        monkeypatch.setattr(Agent,'catalog',catalog_after_capabilities)
        monkeypatch.setattr(Agent,'storage_online',lambda self:True)
        monkeypatch.setattr(Agent,'_reconcile_purged_peer_jobs',lambda self:None)
        monkeypatch.setattr(Agent,'_schedule_library_transfers',lambda self:None)
        monkeypatch.setattr('mn_molecular_design_studio.cluster.replication.capture_identity',lambda:None)
        monkeypatch.setattr('mn_molecular_design_studio.cluster.replication.sync_peer',lambda *args,**kwargs:{})

        agent.peer_heartbeat()


def test_peer_liveness_propagates_checkpoint_probes_and_dispatches_waiting_work(peers,monkeypatch):
    nodes,on=peers
    user,project=account(on)
    transfer(on,0,1)
    reference='weights/rfd4.safetensors'
    needs=NEEDS | {'references':[reference]}
    request={'kind':'workflow','payload':{'workflow':'analysis.ipsae','parameters':{}},
             'project_id':project['id'],'bundle_id':None}
    with on(0):
        waiting=Store().submit(request,needs,user,origin_node=nodes[0]['id'],placement='local')['job']
    with on(1):
        Store().submit(request,needs,user,origin_node=nodes[1]['id'],placement='local')

    def snapshot(self, *, cached_reference_hashes_only=False):
        assert cached_reference_hashes_only
        return copy.deepcopy(SNAPSHOT) | {
            'references':{path:True for path in self._reference_probes},
        }

    monkeypatch.setattr(Agent,'snapshot',snapshot)
    network(peers,monkeypatch,set())
    with on(1):
        Agent().publish_liveness()
    with on(0):
        probes_file=config.home()/('peer-probes-'+nodes[1]['id']+'.json')
        assert reference in json.loads(probes_file.read_text())['references']
        Agent().publish_liveness()
        assert Store().job(waiting['cluster_job_id'],user)['status']=='dispatching'


def test_conflicting_new_usernames_are_preserved_for_admin_review(peers):
    _,on=peers
    account(on)
    transfer(on,0,1); transfer(on,0,2)
    users=[]
    for i in (1,2):
        with on(i):
            admin=auth.list_users()[0]
            users.append(auth.create_user('same-new-name',f'Scientist {i}',PASSWORD,actor=admin))
    transfer(on,1,2)
    with on(2):
        assert next(u for u in auth.list_users() if u['username']=='same-new-name')['id']==users[1]['id']
        with Replica().db() as db:
            assert db.execute('SELECT count(*) FROM conflicts').fetchone()[0]==1


def test_retry_discards_molecular_conflict_superseded_by_tombstone(peers):
    nodes,on=peers
    key='molecule_entry:source-group:mol-stale-entry'
    stale={'key':key,'kind':'molecule_entry','author':nodes[1]['id'],'counter':7,
           'value':{'stale':'snapshot that must not be restored'}}
    with on(2):
        replica=Replica()
        with replica.db() as db:
            replica._write(db,key,'molecule_entry',None,author=nodes[0]['id'],counter=12)
            db.execute('INSERT INTO conflicts VALUES (?,?,?)',
                       (key,json.dumps(stale,separators=(',',':')),'Molecular components are not canonical.'))

        replica.retry_conflicts()

        with replica.db() as db:
            stored=db.execute('SELECT author,counter,value FROM records WHERE key=?',(key,)).fetchone()
            assert (stored['author'],stored['counter'],stored['value'])==(nodes[0]['id'],12,'null')
            assert db.execute('SELECT count(*) FROM conflicts WHERE key=?',(key,)).fetchone()[0]==0
        from mn_molecular_design_studio.molecular_database import MolecularDatabase
        with MolecularDatabase().connection() as db:
            assert db.execute('SELECT count(*) FROM molecules WHERE id=?',('mol-stale-entry',)).fetchone()[0]==0


def test_missing_results_storage_never_dispatches_a_local_peer_job(peers):
    nodes,on=peers
    user,project=account(on)
    with on(1):
        Store().heartbeat(nodes[1]['id'],dict(SNAPSHOT,accept_jobs=False,storage_available=False),[])
        request={'kind':'workflow','payload':{'workflow':'analysis.ipsae'},'project_id':project['id'],'bundle_id':None}
        job=Store().submit(request,NEEDS,user,origin_node=nodes[1]['id'],placement='local')['job']
        assert job['status']=='waiting_for_workstation'
        assert Store().claim(nodes[1]['id']) is None


def test_unclaimed_automatic_work_can_move_but_claimed_work_remains_pinned(peers):
    nodes,on=peers
    user,project=account(on)
    with on(1):
        store=Store()
        store.heartbeat(nodes[0]['id'],copy.deepcopy(SNAPSHOT),[])
        busy=copy.deepcopy(SNAPSHOT); busy['resources']['cpu_free']=0
        store.heartbeat(nodes[1]['id'],busy,[])
        request={'kind':'workflow','payload':{'workflow':'analysis.ipsae'},'project_id':project['id'],'bundle_id':None}
        first=store.submit(request,NEEDS,user,origin_node=nodes[1]['id'])['job']
        assert first['node_id']==nodes[0]['id']
        with store.connect() as db:
            db.execute('UPDATE nodes SET last_seen=0 WHERE id=?',(nodes[0]['id'],))
        store.heartbeat(nodes[2]['id'],copy.deepcopy(SNAPSHOT),[])
        assert store.job(first['cluster_job_id'],user)['node_id']==nodes[2]['id']
        assert store.claim(nodes[0]['id']) is None
        claimed=store.claim(nodes[2]['id'])
        assert claimed['job_id']==first['cluster_job_id']
        with store.connect() as db:
            db.execute('UPDATE nodes SET last_seen=0 WHERE id=?',(nodes[2]['id'],))
        store.heartbeat(nodes[0]['id'],copy.deepcopy(SNAPSHOT),[])
        assert store.job(first['cluster_job_id'],user)['node_id']==nodes[2]['id']
        assert store.claim(nodes[0]['id']) is None


def test_incremental_sync_catches_up_after_disconnection_without_duplicate_records(peers,monkeypatch):
    nodes,on=peers
    user,project=account(on)
    network(peers,monkeypatch,set())
    with on(0):
        peer=config.load()['peers'][0]
        sync_peer(peer,copy.deepcopy(SNAPSHOT))
        first_cursor=Replica().state('peer:'+nodes[1]['id'])['push']
        new=workspace.create_project('Later project',owner_id=user['id'])
        assert Replica().export(first_cursor)['records']
        sync_peer(peer,copy.deepcopy(SNAPSHOT))
        cursor=Replica().state('peer:'+nodes[1]['id'])['push']
        sync_peer(peer,copy.deepcopy(SNAPSHOT))
        assert Replica().state('peer:'+nodes[1]['id'])['push']==cursor
    with on(1):
        assert workspace.validate_project_id(new['id'])==new['id']
        with Replica().db() as db:
            assert db.execute('SELECT count(*) FROM records WHERE key=?',('project:'+new['id'],)).fetchone()[0]==1


def test_filtered_replication_skips_molecular_rows_and_advances_cursor(peers):
    nodes,on=peers
    with on(0):
        replica=Replica()
        with replica.db() as db:
            replica._write(db,'molecule_group:old','molecule_group',{'group':'old'})
            replica._write(db,'project:visible','project',{'name':'visible'})
            replica._write(db,'molecule_entry:old','molecule_entry',{'entry':'old'})
            replica._write(db,'external_library:old','external_library',{'entry':'legacy'})

        full=replica.export()
        assert [row['kind'] for row in full['records']]==[
            'molecule_group','project','molecule_entry','external_library',
        ]

        filtered=replica.export(include_molecular=False)
        assert [row['kind'] for row in filtered['records']]==['project']
        assert filtered['cursor']==full['cursor']
        assert filtered['more'] is False

        # New non-molecular metadata remains visible after the filtered cursor;
        # skipped library records are not rescanned on each heartbeat.
        with replica.db() as db:
            replica._write(db,'job:visible','job',{'status':'completed'})
        next_page=replica.export(filtered['cursor'],include_molecular=False)
        assert [row['kind'] for row in next_page['records']]==['job']


def test_peer_replication_page_limit_is_configurable(peers):
    nodes,on=peers
    from mn_molecular_design_studio import api
    with on(1),TestClient(api.app) as client:
        replica=Replica()
        with replica.db() as db:
            for index in range(8):
                replica._write(db,f'project:page-{index}','project',{'id':f'page-{index}','name':'page'})
        headers={'Authorization':'Bearer '+nodes[0]['token']}
        response=client.get('/api/v1/cluster/node/peer/records?limit=3',headers=headers)
        assert response.status_code==200
        assert len(response.json()['records'])==3
        assert response.json()['more'] is True


def test_molecular_replication_setting_must_be_boolean(peers):
    nodes,on=peers
    with on(0):
        with pytest.raises(ValueError,match='Molecular Database sharing'):
            config.save({'share_molecular_database':'false'})


def test_peer_job_mirror_keeps_counts_but_omits_artifact_catalogs(peers):
    nodes,on=peers
    with on(0):
        job={
            'cluster_job_id':'local-job','task_group':'design','run_id':'run-one',
            'owner_id':'owner','project_id':'project','status':'completed',
            'candidate_summary':{'candidate_count':50,'acceptance_counts':{'accepted':4,'rejected':46}},
            'artifacts':[{'relative_path':f'artifacts/structures/{index}.cif',
                          'sha256':'a'*64,'size':1024} for index in range(3000)],
            'request_summary':{'parameters':{'input_structure':'large-inline-payload'}},
        }
        with Store().connect() as db:
            db.execute(
                'INSERT INTO jobs (id,node_id,local_ref,owner_id,project_id,payload,created_at) '
                'VALUES (?,?,?,?,?,?,?)',
                ('local-job',nodes[0]['id'],'design/run-one','owner','project',json.dumps(job),'now'),
            )
        replica=Replica()
        replica.capture_jobs()
        with replica.db() as db:
            record=db.execute("SELECT value FROM records WHERE key='job:local-job'").fetchone()
        mirrored=json.loads(record['value'])
        assert mirrored['candidate_summary']==job['candidate_summary']
        assert 'artifacts' not in mirrored
        assert 'request_summary' not in mirrored
        assert len(json.dumps(mirrored))<2000


def test_peer_heartbeat_sends_only_changed_compact_job_rows():
    rows=[
        {'task_group':'design','run_id':'a','_signature':[1,2],
         'artifacts':[{'relative_path':'artifacts/large.cif'}],
         'request_summary':{'input_structure':'do-not-send'}},
        {'task_group':'analysis','run_id':'b','_signature':[3]},
    ]
    changed=_changed_peer_jobs(rows,{'design/a':(1,2)})
    assert len(changed)==1 and changed[0]['run_id']=='b'
    assert changed[0]['artifacts']==[] and changed[0]['request_summary']=={}


def test_migration_preserves_identity_and_backs_up_accounts_and_registry(peers,tmp_path):
    nodes,on=peers
    from typer.testing import CliRunner
    from mn_molecular_design_studio.cluster.cli import app
    with on(1):
        config.save({'mode':'worker','coordinator_url':'http://127.0.0.1:18766'})
        own=config.identity(); token=config.load()['node_token']
        with Store().connect() as db:
            members=[dict(r) for r in db.execute('SELECT id,name,token_hash,disabled FROM nodes')]
        manifest=tmp_path/'private-manifest.json'
        manifest.write_text(json.dumps({'schema_version':1,'node_id':own,'members':members,'peers':[{'id':p['id'],'name':p['name'],'url':p['url']} for p in nodes if p['id']!=own]}))
        result=CliRunner().invoke(app,['enable-peers',str(manifest)])
        assert result.exit_code==0,result.output
        assert config.identity()==own and config.load()['node_token']==token
        assert config.is_peer() and not config.is_worker()
        assert list(config.home().glob('before-peers-*/coordinator.sqlite3'))
        assert token not in result.output


def test_legacy_jobs_without_ownership_sync_without_granting_access(peers):
    nodes,on=peers
    with on(0):
        Store().heartbeat(nodes[0]['id'],copy.deepcopy(SNAPSHOT),[{'task_group':'design','run_id':'legacy',
            'owner_id':None,'project_id':None,'status':'completed'}])
        Replica().capture_jobs()
    transfer(on,0,1)
    with on(1):
        admin={'id':'admin','role':'admin'}
        ordinary={'id':'someone','role':'user','project_ids':[]}
        assert Store().search(admin)['total']==1
        assert Store().search(ordinary)['total']==0
        with Replica().db() as db:
            assert db.execute('SELECT count(*) FROM conflicts').fetchone()[0]==0


def test_independent_workstation_settings_render_without_coordinator_controls(peers,monkeypatch):
    nodes,on=peers
    from mn_molecular_design_studio.cluster import ui
    from streamlit.testing.v1 import AppTest
    with on(1):
        monkeypatch.setattr(ui,'_request',lambda *a,**k:{'nodes':Store().nodes()})
        app=AppTest.from_string('from mn_molecular_design_studio.cluster.ui import settings\nsettings({"id":"admin","role":"admin"},"token")')
        app.session_state["workstations-target"] = "Connection"
        app.run()
        assert not app.exception
        assert app.selectbox[0].value=='peer'
        assert any('stored locally' in c.value for c in app.caption)
        assert not any('coordinator' in e.label.casefold() for e in app.expander)


def test_acceptance_reply_releases_next_staging_request_without_catalog_heartbeat(peers):
    nodes, on = peers
    user, project = account(on)
    with on(0):
        store = Store()
        request = {'kind':'workflow', 'project_id':project['id'], 'payload':{'workflow':'analysis.ipsae'}}
        store.submit(request, NEEDS, user, origin_node=nodes[0]['id'], placement=nodes[0]['id'])
        second = store.submit(request, NEEDS, user, origin_node=nodes[0]['id'], placement=nodes[0]['id'])['job']
        assert store.job(second['cluster_job_id'], user)['status'] == 'waiting_for_workstation'
        command = store.claim(nodes[0]['id'])
        store.finish(nodes[0]['id'], command['id'], command['lease_token'], response={'job':{
            'task_group':'analysis', 'run_id':'accepted-first', 'run_dir':'/runs/analysis/accepted-first',
            'status':'queued', 'tool':'ipsae'}})
        assert store.job(second['cluster_job_id'], user)['status'] == 'dispatching'


def test_peer_source_job_lookup_uses_coordinator_authorization(monkeypatch):
    monkeypatch.setattr(config, "load", lambda: {"mode": "peer"})
    calls = []
    expected = {"cluster_job_id": "remote-job", "project_id": "authorized-project"}
    monkeypatch.setattr(transport, "request", lambda path, *, token: (
        calls.append((path, token)) or expected
    ))

    result = service.lookup_job("cluster:remote-job", {"id": "student"}, "session-token")

    assert result == expected
    assert calls == [("/api/v1/cluster/jobs/remote-job", "session-token")]


def test_peer_analysis_from_remote_source_submits_to_coordinator_with_owned_artifact(monkeypatch, tmp_path):
    node_id = str(uuid.uuid4())
    project_id = "remote-project"
    captured = []
    monkeypatch.setattr(config, "load", lambda: {"mode": "peer", "default_placement": "auto"})
    monkeypatch.setattr(config, "identity", lambda: str(uuid.uuid4()))
    monkeypatch.setattr(service, "lookup_job", lambda *_args: {
        "cluster_job_id": "remote-job", "project_id": project_id,
        "node_id": node_id, "local_reference": "design/source-run",
    })
    monkeypatch.setattr(service, "schema_check", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(service.capabilities, "requirements", lambda *_args, **_kwargs: {"cpu_threads": 1})
    monkeypatch.setattr(service.bundles, "pack", lambda payload, **_kwargs: (payload, None, []))
    monkeypatch.setattr(service.bundles, "referenced_nodes", lambda *_args: {node_id})
    monkeypatch.setattr(service, "accept_submission", lambda *_args: pytest.fail(
        "A peer must forward a remote-source analysis to the coordinator."
    ))
    monkeypatch.setattr(transport, "request", lambda path, payload=None, **kwargs: (
        captured.append((path, payload, kwargs)) or {"job": {"cluster_job_id": "analysis-job"}}
    ))

    result = service.submit_from_api({
        "schema_version": 1, "workflow": "analysis.biotite_interface", "project_id": project_id,
        "source_job": "cluster:remote-job",
        "parameters": {"selected_structure_path": f"cluster://{node_id}/design/source-run/complex.cif"},
        "execution": {"placement": "auto", "idempotency_key": "analysis-on-remote-source"},
    }, {"id": "student", "role": "user"}, request_dir=tmp_path, token="session-token",
       authorize_path=lambda _path: None)

    assert result["job"]["cluster_job_id"] == "analysis-job"
    assert captured[0][0] == "/api/v1/cluster/submissions"
    assert captured[0][1]["project_id"] == project_id
    assert captured[0][1]["payload"]["source_job"] == f"cluster://{node_id}/design/source-run"
    assert captured[0][1]["payload"]["parameters"]["selected_structure_path"].startswith(f"cluster://{node_id}/")
    assert captured[0][1]["placement"] == "auto"
    assert captured[0][2]["token"] == "session-token"


def test_results_admin_labels_use_authorized_job_identity_and_sync_both_ways(peers, monkeypatch):
    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.cluster import result_history as history

    nodes, on = peers
    network(peers, monkeypatch, set())
    admin, project = account(on)
    node = nodes[0]["id"]
    job_id = config.job_id(node, "analysis/demo")
    path = "/api/v1/cluster/jobs/" + job_id
    with on(0):
        student = auth.create_user("student", "Student", PASSWORD, actor=admin)
        auth.change_password(student["id"], NEW_PASSWORD, forced=True)
        auth.grant_project_access(project["id"], student["id"], actor=admin)
        outside = auth.create_user("outside", "Outside", PASSWORD, actor=admin)
        auth.change_password(outside["id"], NEW_PASSWORD, forced=True)
        store = Store()
        row = dict(task_group="analysis", run_id="demo", status="completed",
                   owner_id=admin["id"], project_id=project["id"])
        store.heartbeat(node, SNAPSHOT, [row])
        store.heartbeat(node, SNAPSHOT, [], [])
        before = store.job(job_id, admin)
        Replica().capture_jobs()
        edit = dict(identity=history.identity(before), label="Retired", expected="Unavailable")
        with TestClient(api.app) as client:
            token = auth.authenticate("scientist", PASSWORD)[1]
            headers = {"Authorization": "Bearer " + token}
            assert client.put(path + "/history-label", json=edit).status_code == 401
            for bad in (dict(edit, identity="another"), dict(edit, label="Migrated")):
                assert client.put(path + "/history-label", headers=headers, json=bad).status_code == 422
            assert client.put(path + "/history-label", headers=headers, json=edit).status_code == 200
            assert client.get(path, headers=headers).json()["history_label"] == "Retired"
        config.save({"share_molecular_database": False})
        sync_peer(nodes[1], SNAPSHOT)
    with on(1), TestClient(api.app) as client:
        config.save({"share_molecular_database": False})
        for login in ("outside", "student", "scientist"):
            token = auth.authenticate(login, PASSWORD if login == "scientist" else NEW_PASSWORD)[1]
            headers = {"Authorization": "Bearer " + token}
            page = client.get("/api/v1/cluster/jobs", headers=headers).json()
            if login == "outside":
                assert page["items"] == []
                assert client.get(path, headers=headers).status_code == 404
            else:
                assert page["items"][0]["history_label"] == "Retired"
            change = dict(edit, expected="Retired", label="Test")
            response = client.put(path + "/history-label", headers=headers, json=change)
            assert response.status_code == (200 if login == "scientist" else 403)
        sync_peer(nodes[0], SNAPSHOT)
    with on(0):
        assert history.load_labels() == {edit["identity"]: "Test"}
        assert Store().job(job_id, admin) == before
        with TestClient(api.app) as client:
            token = auth.authenticate("scientist", PASSWORD)[1]
            clear = dict(edit, expected="Test", label="Unavailable")
            response = client.put(path + "/history-label", headers={"Authorization": "Bearer " + token}, json=clear)
            assert response.status_code == 200
        sync_peer(nodes[1], SNAPSHOT)
    with on(1):
        assert history.load_labels() == {}
        assert Store().job(job_id, admin)["status"] == "completed"


def test_result_labels_converge_through_relay_and_late_import_cannot_restore_a_clear(peers):
    from mn_molecular_design_studio.cluster import result_history as history

    nodes, on = peers
    admin = {"role": "admin"}
    first = dict(task_group="analysis", run_id="demo", status="completed", node_id=nodes[0]["id"],
                 data_state="not_found")
    second = dict(first, node_id=nodes[1]["id"])
    key, other = history.identity(first), history.identity(second)
    with on(0):
        history.set_label(admin, first, "Retired")
        history.set_label(admin, second, "Test")
    with on(1):
        history.set_label(admin, first, "Test")
    # Two disconnected admins edited the same label. The workstations must
    # agree after reconnecting, independent of delivery order.
    old_records = transfer(on, 0, 1)
    transfer(on, 1, 0)
    with on(0):
        expected = history.load_labels()
        assert expected[other] == "Test"
    with on(1):
        assert history.load_labels() == expected
        history.set_label(admin, first, "Unavailable")
    with on(2):
        config.atomic_json(config.home() / "result-labels.json", {key: "Retired"})
        assert history.load_labels() == {key: "Retired"}
    transfer(on, 1, 2)
    with on(2):
        Replica().receive(old_records)
        assert history.load_labels() == {other: "Test"}
    transfer(on, 2, 0)
    with on(0):
        assert history.load_labels() == {other: "Test"}


def test_result_labels_wait_for_peer_upgrade_without_blocking_ordinary_records(peers, monkeypatch):
    from mn_molecular_design_studio.cluster import result_history as history

    nodes, on = peers
    network(peers, monkeypatch, set())
    admin, _ = account(on)
    row = dict(task_group="analysis", run_id="demo", status="completed", node_id=nodes[0]["id"],
               data_state="not_found")
    real_request = transport.request

    def older_peer(path, payload=None, **options):
        if path.endswith("/peer/records") and payload:
            assert all(item["kind"] != history.LABEL_KIND for item in payload["records"])
        response = real_request(path, payload, **options)
        if path.endswith("/peer/hello"):
            response["replication_features"].remove(history.LABEL_FEATURE)
        return response

    with on(0):
        history.set_label(admin, row, "Retired")
        with monkeypatch.context() as legacy:
            legacy.setattr(transport, "request", older_peer)
            sync_peer(nodes[1], SNAPSHOT)
    with on(1):
        assert history.load_labels() == {}
        assert auth.authenticate("scientist", PASSWORD)[0]["id"] == admin["id"]
    with on(0):
        sync_peer(nodes[1], SNAPSHOT)
    with on(1):
        assert history.load_labels() == {history.identity(row): "Retired"}


def test_peer_scheduler_queue_only_shares_aggregates_with_trusted_nodes(peers, monkeypatch):
    from unittest.mock import Mock

    from mn_molecular_design_studio import api
    from mn_molecular_design_studio.engine.workflow_engine.core import central_scheduler as scheduler

    nodes, on = peers
    source, target = nodes[:2]
    endpoint = "/api/v1/cluster/node/peer/scheduler-queue"
    client = Mock()
    client.status.return_value = {"job_counts": {"queued": 1}, "workers": []}
    client.list_jobs.return_value = [{"status": "queued", "app_id": "mn-benchmark", "campaign_id": "private",
                                      "job_id": "private", "payload": {"name": "private"}}]
    client.campaign_status.return_value = {"app_id": "mn-benchmark", "campaign_id": "private", "paused": True}
    monkeypatch.setattr(scheduler, "_client", lambda **kw: client)

    with on(1), TestClient(api.app) as http:
        assert http.get(endpoint).status_code == 401
        assert http.get(endpoint, headers={"Authorization": "Bearer " + target["token"]}).status_code == 403
        client.status.assert_not_called()
        headers = {"Authorization": "Bearer " + source["token"]}
        result = http.get(endpoint, headers=headers)
        assert result.status_code == 200
        assert result.json() == {"node_id": target["id"], "queue": [
            {"app_id": "mn-benchmark", "waiting": 0, "paused": 1, "paused_campaigns": 1,
             "running": 0, "unverified": 0},
        ]}
        client.status.side_effect = RuntimeError("private scheduler details")
        error = http.get(endpoint, headers=headers)
        assert error.status_code == 503 and "private" not in error.text
