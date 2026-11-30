"""Initialise isolated experiment storage; preserve source databases and existing roles.

Uses local dotenv credentials without storing them in output or provenance.
No experiment run is registered or optical-flow payload generated here.
"""
from datetime import datetime, timezone
from pathlib import Path
import json

from dotenv import dotenv_values
from pymongo import MongoClient
from pysteps_param import get_db

DATABASE = 'BOM_motion_evolution'
ROOT = Path(__file__).resolve().parents[1]


def initialize():
    administrator = dotenv_values(Path.home()/'.rainfields_admin.env')
    user = dotenv_values(Path.home()/'.rainfields_user.env')
    host = administrator.get('MONGO_HOST','localhost')
    port = int(administrator.get('MONGO_PORT',27017))
    if (user.get('MONGO_HOST','localhost'),int(user.get('MONGO_PORT',27017))) != (host,port):
        raise ValueError('Admin and research credentials refer to different servers')
    client = MongoClient(host=host,port=port,username=administrator['ADMIN_USER'],
        password=administrator['ADMIN_PWD'],authSource=administrator.get('AUTH_DB','admin'),
        serverSelectionTimeoutMS=5000)
    client.admin.command('ping')
    auth = client[user.get('AUTH_DB','admin')]
    info = auth.command('usersInfo',user['DB_USER'])['users']
    if len(info) != 1:
        raise ValueError('Expected one existing research user')
    roles_before = info[0]['roles']
    scope = {'role':'readWrite','db':DATABASE}
    role_added = scope not in roles_before
    target = client[DATABASE]
    metadata_id = 'background_residual_lk_v1'
    contract = dict(schema_version=1,purpose='Background-compensated backward LK and motion-evolution research',
        source_databases=['BOM','BOM_advection'],source_policy='Read sources without copying or modifying rainfall',
        tracking_direction='current_to_previous',image_order=['r(t)','globally_aligned_r(t-1)'],
        residual_displacement='backward pixels from current origin x to aligned previous coordinate x+r',
        original_previous_source='x+r-g, where g is forward global displacement in pixels',
        residual_forward_equivalent_velocity='-r*pixel_size_metres/actual_interval_seconds',
        total_forward_equivalent_velocity='(g-r)*pixel_size_metres/actual_interval_seconds',
        vector_coordinates='x_column_y_row; rows_increase_projected_y',
        residual_interpretation='May have nonzero mean and long-range structure; not forced high-pass',
        missing_policy='Explicit unavailable status and reason; no synthetic zero vectors')
    existing = target.experiment_metadata.find_one({'_id':metadata_id})
    if existing is not None:
        if existing.get('contract') != contract:
            raise ValueError('Existing experiment metadata conflicts with setup contract')
    elif target.list_collection_names():
        raise ValueError('Refusing to initialise a nonempty database without matching experiment metadata')
    if role_added:
        auth.command('grantRolesToUser',user['DB_USER'],roles=[scope])
    roles_after = auth.command('usersInfo',user['DB_USER'])['users'][0]['roles']
    assert all(r in roles_after for r in roles_before) and scope in roles_after
    # Reconnect through the ordinary package API and verify normal-user access.
    db = get_db(target_db=DATABASE)
    db.command('ping')
    for collection in ['experiment_metadata','runs','events','pairs','reconstructions',
                       'sparse_oflow.files','sparse_oflow.chunks','dense_oflow.files','dense_oflow.chunks']:
        if collection not in db.list_collection_names():
            db.create_collection(collection)
    for name in ['pairs','reconstructions']:
        db[name].create_index([('run_id',1),('storm_id',1),('valid_time',1)],unique=True)
    db.events.create_index([('run_id',1),('storm_id',1)],unique=True)
    for bucket in ['sparse_oflow','dense_oflow']:
        db[bucket+'.files'].create_index([('filename',1),('uploadDate',1)])
        db[bucket+'.chunks'].create_index([('files_id',1),('n',1)],unique=True)
    created = datetime.now(timezone.utc)
    db.experiment_metadata.update_one({'_id':metadata_id},{'$setOnInsert':dict(
        contract=contract,created_utc=created,setup_status='ready_no_experiment_started',
        worktree=str(ROOT),branch='experiment/motion-evolution')},upsert=True)
    readback = db.experiment_metadata.find_one({'_id':metadata_id})
    assert readback['contract']==contract
    assert db.client.BOM.field_catalogue.find_one({}, {'_id':1}) is not None
    assert db.client.BOM_advection.pairs.find_one({}, {'_id':1}) is not None
    report = dict(verified_utc=datetime.now(timezone.utc).isoformat(),database=DATABASE,
        authentication='Existing research user, credentials loaded from local dotenv files',
        database_scoped_role_added=role_added,previous_roles_preserved=True,
        metadata_read_write_verified=True,source_read_access_verified=True,
        collection_counts={c:db[c].count_documents({}) for c in sorted(db.list_collection_names())},
        unique_pair_index_verified=any(i.get('unique') and [key for key,_ in i['key']]==['run_id','storm_id','valid_time']
            for i in db.pairs.index_information().values()),
        experiment_status='not_started',source_database_writes=False)
    assert report['unique_pair_index_verified']
    output = ROOT/'results'/('database_setup_'+created.strftime('%Y%m%dT%H%M%SZ'))
    output.mkdir(parents=True,exist_ok=False)
    (output/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (output/'setup_source.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(archive=str(output),**report),indent=2))
    client.close()
    db.client.close()


if __name__=='__main__':
    initialize()
